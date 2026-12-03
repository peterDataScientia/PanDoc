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
