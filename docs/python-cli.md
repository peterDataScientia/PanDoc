# Local Python and CLI preview

Use Python 3.11 and an environment with compatible binary Vina wheels.
Install from the feature branch before PyPI publication:

    python -m pip install --only-binary=vina "git+https://github.com/peterDataScientia/PanDoc.git@feature/pip-python-cli"

In Google Colab use %pip with the same arguments, then restart the runtime if necessary.
The distribution name and public import are pandocklab; the legacy internal pandoc package remains unchanged.

    pandocklab --help
    pandocklab dock --receptor receptor.pdbqt --ligand ligand.pdbqt --center 10 12 15 --size 20 20 20 --output run1
    pandocklab batch --receptors proteins --ligands ligands --center 10 12 15 --size 20 20 20 --output screen1 --workers 4 --cpu 2

The coordinates above are examples only. Determine each box scientifically.
CLI batch uses the same box for all receptors; only use that when appropriate.
The Python API also accepts center/size mappings keyed by resolved receptor path.

    from pandocklab import dock
    rows = dock("receptor.pdbqt", "ligand.pdbqt", center=[10,12,15],
                size=[20,20,20], output="run2")

Use prepared receptors and Meeko-compatible ligand PDBQT (with reconstruction metadata).
No automatic protonation, preparation or redocking certification is performed.
Jobs reuse pandoc.worker locally, not the remote GitHub Actions compute service.
Each output directory must be new; logs, configuration, status, PDBQT, SDF and scores
are retained. Batch writes summary.csv and reports individual failures.
Workers execute separate processes on one host; use scheduler allocation on HPC.
This is not a distributed scheduler or a Windows installer update.
PyPI publication and platform validation are pending.

## Shared desktop-style CLI

The wheel also installs the existing `pandock` command, with the same campaign layout and review rules as Windows desktop v0.4.1. Use Python 3.11, 3.12 or 3.13 for the distribution CI targets. Other runtimes are not certified.

    pandock init MyProject
    cd MyProject
    pandock inspect --input structures
    pandock prepare receptors --input structures --ph 7.4 --repair
    pandock review --approve
    pandock prepare ligands --input compounds --ph 7.4
    pandock grid --residue-map residues.csv --padding 5
    pandock submit --workers 2 --threads 1 --foreground
    pandock results

Review protonation and grid selection before submission; no automatic acceptance of unresolved histidine states or excluded cofactors. For batch jobs use a receptor-specific grids.csv, not a shared box for unrelated proteins. See the existing Windows CLI documentation on feature/windows-desktop-installer for campaign commands. The pip package and native desktop installer have separate release versions. Existing desktop v0.4.1 already includes pandock.exe; no new installer is necessary merely to expose that command.

## Publishing

Package distribution workflow builds wheel and sdist, checks metadata, and runs installed CLI smoke tests in clean environments. The manually dispatched Publish PanDockLab to PyPI workflow uses GitHub OIDC. A PyPI owner must register a pending trusted publisher for owner peterDataScientia, repository PanDoc, workflow publish-python.yml, environment pypi (and confirm the project name is available). Do not publish until the matrix passes. No API token is stored in source control.

## Windows pip installation: native Vina backend

The Windows wheel does not require the unavailable Vina Python binding. Download the official AutoDock Vina 1.2.7 Windows executable from https://github.com/ccsb-scripps/AutoDock-Vina/releases/tag/v1.2.7 and place it on PATH as vina.exe, or set the full executable path in PowerShell:

    $env:PANDOC_VINA_EXE = "C:\\tools\\vina.exe"
    pandock --help

This is required for docking, not for installation or inspection. The desktop installer already bundles its own Vina executable. Linux/macOS use the Python binding where a compatible wheel exists. Supported Python versions are 3.11, 3.12 and 3.13. Pandas is installed explicitly for Molscrub.

Python 3.13 support is subject to the release-gated scientific tests for v0.1.1. Colab: `%pip install --upgrade pandocklab`.

### v0.1.1 native backend
Release distributions include pinned official Vina 1.2.7 binaries for Linux x86_64/aarch64, macOS x86_64/arm64 and Windows x64. Python 3.13 uses the bundled executable where bindings are unavailable; no manual Vina installation is needed for these published wheels. The source checkout requires `python scripts/vendor_vina.py` or an explicit `PANDOC_VINA_EXE`. CI records asset SHA-256 values and the resolver validates packaged bytes; upstream did not provide independent digests for these release assets. Native executable support is subject to platform tests.
