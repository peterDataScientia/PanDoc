# PanDockLab

[![PyPI](https://img.shields.io/pypi/v/pandocklab)](https://pypi.org/project/pandocklab/)
[![Python versions](https://img.shields.io/pypi/pyversions/pandocklab)](https://pypi.org/project/pandocklab/)

PanDockLab is a Python toolkit and command-line interface for molecular docking, structure preparation and reproducible receptor–ligand screening using AutoDock Vina. It is designed for computational chemistry, cheminformatics and structure-based drug discovery workflows.

## Installation

Use Python 3.11–3.14 in an isolated environment. The package CLI has passed installation and end-to-end smoke tests on Linux and Windows for these versions. macOS compatibility remains unverified. Python 3.14 uses the native Vina executable when Python bindings are unavailable; the isolated PROPKA 3.5.1 compatibility adapter preserves the original parameter parser and review workflow. The separate Streamlit web deployment still recommends Python 3.11.

```bash
python -m pip install pandocklab
pandocklab --version
pandocklab --help
pandock --help
```

## Quick start: dock prepared structures

Provide receptor and ligand PDBQT files and a scientifically justified docking box. The coordinates below are illustrative, not a validated binding site.

```bash
pandocklab dock --receptor receptor.pdbqt --ligand ligand.pdbqt --center 10 20 30 --size 20 20 20 --output docking_run --cpu 2 --seed 42 --exhaustiveness 16
```

The output directory must not already exist. The run records configuration, worker logs and docking results.

## Python API

```python
from pandocklab import dock

poses = dock(
    receptor="receptor.pdbqt",
    ligand="ligand.pdbqt",
    center=[10, 20, 30],
    size=[20, 20, 20],
    output="api_run",
    cpu=2,
    seed=42,
    exhaustiveness=16,
)
print(poses)
```

## Batch docking

```bash
pandocklab batch --receptors proteins --ligands ligands --center 10 20 30 --size 20 20 20 --output batch_run --workers 2 --cpu 1
```

This command screens the Cartesian product of prepared PDBQT files and writes a summary CSV. Use a shared box only when justified for all receptors. The Python batch API also accepts receptor-specific box mappings.

## Structure preparation and project workflows

The `pandock` CLI provides project initialization, structure inspection, receptor preparation, protonation review, ligand preparation, receptor-specific grid generation and docking campaign submission.

```bash
pandock init my_project
cd my_project
pandock inspect --help
pandock prepare receptors --help
pandock prepare ligands --help
pandock review --help
pandock grid --help
pandock submit --help
```

Receptor preparation uses PDBFixer (optional heavy-atom repair), PROPKA and Meeko; ligand preparation supports RDKit, Molscrub and Meeko. Review chemical states and preparation reports before submitting docking jobs.

## Scientific scope

Docking scores are model-dependent estimates, not measured binding affinities. Validate the receptor, ligand state, search box and docking protocol using suitable controls before interpreting results. Metal-containing, covalent and other specialized systems may require curated preparation.

## Resources

- [Source code and full documentation](https://github.com/peterDataScientia/PanDoc)
- [Web workbench](https://pandoc.streamlit.app/)
- [Issues and feedback](https://github.com/peterDataScientia/PanDoc/issues)
- [PyPI](https://pypi.org/project/pandocklab/)
