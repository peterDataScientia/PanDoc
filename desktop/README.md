# PanDockLab Desktop (Windows)

This folder adds a Windows distribution **without changing** the Streamlit Cloud entry point `app.py`.

## Distribution
Run **Actions → Build PanDockLab Windows Installer → Run workflow** on GitHub.
If CI succeeds, download the `PanDockLab-Setup-Windows-x64` workflow artifact. It contains the installer. A successful build is **not** proof that docking workflows have passed end-to-end tests.

- Windows 10/11 x64, Microsoft Edge WebView2 runtime required.
- Installs PanDockLab shortcut in Start Menu; optional desktop shortcut.
- Streamlit runs on an ephemeral localhost port bound to `127.0.0.1`, inside a pywebview window.
- Closing the window stops the local Streamlit server.
- Local session data is kept under `%USERPROFILE%\PanDocData\pandoc` (not silently deleted by uninstaller).
- Internet is required for external searches and remote workers. Credentials and worker access are **not** bundled.
- Docking software may need extra validation on actual Windows hosts (including binary compatibility, scientific package resources, and subprocess executables).
- Installer is currently unsigned; Windows SmartScreen may warn until code signing is arranged.


## In-app updates (Windows desktop only)

The **Software updates** panel is in the PanDockLab sidebar. Select **Check for updates**, then **Download and install update** when a newer stable release exists. The download is verified against the matching SHA-256 release manifest before installation; if verification fails the installed application remains untouched. **Save running experiments and close the PanDockLab window** once the verified updater reports it is ready. A detached Windows helper waits until that installed PanDockLab executable exits, installs the update in place, and reopens PanDockLab. A failed update leaves a diagnostic in `%USERPROFILE%\\PanDocData\\updates\\update-result.log`.

- The first updater-enabled installer must be installed manually. Older beta installers cannot acquire the updater automatically.
- Only published non-prerelease `pandoc-desktop-vX.Y.Z` tags in the official `peterDataScientia/PanDoc` GitHub repository are considered.
- Each release includes **PanDockLab-Setup-Windows-x64.exe** and its `.sha256` manifest, plus legacy **PanDoc-Setup-Windows-x64.exe** and its `.sha256` manifest for already-installed updaters.
- Tag releases only after testing. GitHub Actions builds the executable and publishes both files on a `pandoc-desktop-vX.Y.Z` tag push; `desktop/VERSION` must match `X.Y.Z`.
- The updater does not run on the hosted Streamlit app, and does not modify data in `PanDocData`.
- A SHA-256 checksum checks download integrity; it is not a substitute for Windows Authenticode signing. The installer is currently unsigned and Windows may show a SmartScreen prompt.
- A GitHub Actions ZIP artifact is a test build, **not** an update release.

## Naming and safe upgrade migration

PanDockLab is the new public name, previously PanDoc. This initial rename **deliberately retains** the original Inno Setup AppId, install location, internal `PanDoc.exe`, `pandoc` Python package, `PANDOC_*` environment variables, and the `%USERPROFILE%\\PanDocData` data folder. This prevents new installations from overwriting neither project data nor breaking the existing updater. The visible Start Menu and desktop shortcut are named **PanDockLab**. Windows executable names, persistent directory names and the GitHub repository slug can be migrated later after an end-to-end upgrade test.

**Critical:** Existing installers check `peterDataScientia/PanDoc`, `pandoc-desktop-vX.Y.Z`, and `PanDoc-Setup-Windows-x64.exe`. Keep those available in releases until all supported older clients have upgraded. The workflow publishes an identical PanDockLab-named installer copy for new installations. Do not rename the GitHub repository before the legacy updater's redirect behavior is confirmed. The initial public branding does not constitute a verified rename of the GitHub repository, Streamlit Cloud URL, or Windows binary signature.

## Official PanDockLab artwork
The user-approved subtitle-free logo is saved as `assets/pandocklab_selected_logo.webp.b64`, a portable base64-encoded WebP file. The web interface displays that exact artwork. `desktop/build_icon.py` derives a compact emblem from **the same image** for the Windows executable, Start Menu shortcuts and Inno Setup installer icon; it does not draw a substitute icon. The original full-resolution source is retained separately outside this repository as a conversation image. Keep the source image unchanged unless the software owner approves another design.

## Developer quick test

In a Windows Python 3.11 environment with repository requirements installed:

```powershell
python -m pip install -r desktop/requirements.txt
python desktop/launcher.py
```

## Release checklist
1. CI imports and PyInstaller build pass.
2. Install on a fresh Windows 10 and Windows 11 machine.
3. Test app startup, PDB lookup, PubChem, ligand/receptor preparation, docking, results/export.
4. Confirm uninstall and persistence of user data.
5. Publish a versioned release only after acceptance testing.

Note: packaged WebView2 is not part of the installer. Install the Microsoft Edge WebView2 runtime if missing.


## Command line (v0.4.0)

The same Windows installer includes a native console executable, pandock.exe,
and registers its installation folder on the current user's PATH. After an
upgrade, open a **new CMD or PowerShell window** (restart the terminal app if
needed). No separate Python, Conda, WSL, API key or hosted service is needed
for local docking.

    pandock --version
    pandock --help
    pandock init CASSAVA_LINAMARASE
    cd CASSAVA_LINAMARASE

Place prepared receptor PDBQT files in proteins/ and prepared ligand PDBQT
files in ligands/. The ligand PDBQT should retain Meeko's chemical metadata
for SDF reconstruction. Edit grids.csv: provide one row per exact receptor
filename, with the coordinates and dimensions of the validated docking box
in Angstroms. Do not reuse coordinates from unrelated receptor frames.

Example CSV (illustrative coordinates, not scientific grid recommendations):

    receptor,center_x,center_y,center_z,size_x,size_y,size_z
    model01.pdbqt,10,20,30,20,20,20
    model02.pdbqt,11,19,29,20,20,20

Submit the full receptor x ligand x seed matrix:

    pandock submit --receptors proteins --ligands ligands --grids grids.csv --workers 4 --threads 2 --exhaustiveness 32 --poses 9 --seeds 2026 2027 2028
    pandock jobs
    pandock status
    pandock watch
    pandock results

Each search has its own directory with config, status, native log, PDBQT
poses, SDF and JSON scores. The manifest records the input copies and SHA-256
checksums, grid settings, seeds and requested CPU settings. The consolidated
results.csv identifies the receptor, ligand, seed, pose rank and Vina score;
paths are relative to the campaign directory.

    pandock cancel
    pandock resume
    pandock results

Commands select the newest campaign in the current project unless an explicit
campaign ID is supplied. Use --project BEFORE the subcommand to select another
project. Submit and resume launch detached local controllers; use --foreground
on either for a blocking run. Cancel is cooperative: searches already started
finish before cancellation. Resume skips completed searches with intact
outputs and retries incomplete ones; it refuses to start while another
controller or orphaned task process is active. Inspect controller.log or
task worker.log if a run fails. Finish or cancel all active CLI campaigns
before applying desktop updates; preserve project directories.

Scope and limits: prepared PDBQT matrix docking only, up to 100,000 searches
per campaign, 1-5 distinct seeds, Vina exhaustiveness 1-64, poses 1-20, box
dimensions up to 60 A. Workers x threads must not exceed available logical
CPUs; threads must not exceed exhaustiveness. Set the worker count with RAM
and other concurrently running programs in mind. Multiple simultaneous
campaigns/GUI jobs do not share a global CPU allocator. Each search uses the
existing scientific worker and bundled Vina executable; no claim is made
about screening throughput or affinity accuracy. Bulk protein/ligand
preparation, HPC scheduler integration and REST expansion are later phases.
The CLI writes its own project campaign records, not Streamlit session state.


## Complete command-line workflow (v0.4.1)

After installing the update, open a fresh terminal. The commands below run
locally using the same scientific libraries as the GUI.

    pandock init MyProject
    cd MyProject
    pandock inspect --input structures --output inspection
    pandock prepare receptors --input structures --output proteins --ph 7.4 --repair

Put original protein PDB/mmCIF files in structures/. The last command analyzes
all structures, optionally repairs missing heavy atoms (not missing loops),
runs PROPKA and writes proteins/_review/<model>/review.csv, prediction.json,
structure_report.json, and raw prediction/log files. It does not publish
PDBQT until you approve the review. Review every proposed state, resolve blank
histidines as HID/HIE/HIP, and change other selected states if appropriate.
Review coordinate warnings, catalytic residues and repair changes. Then:

    pandock review --output proteins --approve

Alternatively supply --histidine HIE (or HID/HIP) explicitly on review to
fill blank histidines, only if that policy is scientifically justified.
No default histidine tautomer is silently chosen. Unsupported CYS/TYR/ARG
ionization proposals are blocked for curated preparation. Nonprotein
components are rejected unless --protein-only explicitly authorizes their
exclusion; do not use this option for essential cofactors, ions or covalent
ligands. Alternate conformers require an explicit --alternate preference.
Receptor preparation keeps reviewed input snapshots and checksums. Use a
fresh output directory for changed structures or changed reviews.

For ligands use compounds/ligands.csv with header name,smiles, or supply SDF
or SMI files. Include explicit stereochemistry. Example:

    pandock prepare ligands --input compounds --output ligands --ph 7.4

Molscrub enumerates up to --max-states (default 16) distinct microstates per
compound and Meeko generates PDBQT plus SDF. All successful states are
included, not necessarily equally populated or biologically active. Review
ligand_preparation.json before screening. For a chemically specified input
state instead of pH enumeration, replace --ph with --as-is. Preparation
returns a nonzero code if any input fails; inspect the reports and resolve
failures before submission.

Provide binding-site residue IDs mapped individually to each receptor's
numbering and chain. Example residues.csv (illustrative):

    receptor,residues
    model_a.pdbqt,A:10 A:20 A:30
    model_b.pdbqt,A:12 A:22 A:32

    pandock grid --receptors proteins --residue-map residues.csv --padding 5

This builds a bounding box around selected nonhydrogen atoms in each
receptor's own coordinate frame. Verify pocket coverage and grid size;
it does not predict a binding site. Explicit numeric grids.csv remains
supported for validated reference-based grids. Do not assume mapped residue
numbers match across different structures.

    pandock submit --workers 4 --threads 1 --exhaustiveness 16 --seeds 2026
    pandock watch
    pandock results

The current CLI supports ordinary protein-only rigid receptors, pH-aware
ligand preparation and local docking; specialist metal/cofactor workflows,
HPC scheduling and flexible receptor docking are not added by this update.
Finish active campaigns before upgrading the installed application.
