# Reproducing the AuCl and AgCl comparisons

## What runs from a clean clone

Run `python verify_results.py` from the repository root. It uses only the Python standard library. No cluster access, GitHub credentials or proprietary potentials are needed for this check.

| Included path | Purpose |
| --- | --- |
| `data/runs/<system>/relax/` | Initial coordinates, control files, optimization log and final geometry |
| `data/runs/<system>/dos/` | Static input structure, settings, energy log and sampled eigenvalues |
| `data/summary.csv` | Reference values from the high-precision energy, structure and band analysis |
| `data/structures/` | Optimized structures in Crystallographic Information File format, exported without imposing a space group |
| `data/dos/` | Total, element and orbital densities per electronvolt per formula unit on the original energy grids |
| `data/tables/` | Calculation audit, energy comparisons, structural measurements and electronic results |
| `parents/` | Conventional starting cells for the two native compounds |

The static `OSZICAR` files report a rounded final zero-smearing energy E₀. Divide by the metal–chloride pair count (8 for each chain cell, 4 for each rocksalt cell). Subtract the lowest energy per pair for that compound, then multiply by 96.48533 to convert electronvolts per pair to kilojoules per mole. The workbook uses the higher-precision static results. Never subtract total energies of cells with different formula unit counts directly.

The check counts chloride images within 3.2 Å of each metal and rejects a structure if that cutoff approaches a neighbouring shell. This check assumes the supplied axis-aligned cells and direct coordinates. For the non-spin-polarized models, the script compares the minimum energy of band *n* + 1 with the maximum of band *n*, where *n* is half the electron count. A negative separation is stored as a positive overlap and a zero gap. Notebook 03 additionally checks occupations, band crossings and the density of states.

## Full analysis environment

Use either the Conda specification or the pinned pip packages with Python 3.11. Run these commands from a clean clone, with the desired environment activated.

```bash
conda env create -f environment.yml
conda activate vasp-analysis
python -m pip check
python -m ipykernel install --user --name vasp-analysis --display-name "Python (vasp-analysis)"
jupyter lab
```

For an existing Python 3.11 virtual environment, use `python -m pip install -r requirements.txt` in place of the two Conda commands. Select the registered kernel. Sumo's `sumo-dosplot` and `sumo-bandplot` commands must be available in the activated environment.

## Rebuild the primary calculations

The full notebooks read four directories at the **repository root** named `AuCl_chain`, `AuCl_rocksalt`, `AgCl_chain` and `AgCl_rocksalt`. Each has a `relax/` and a `dos/` subdirectory. The example below is for a Unix shell with a licensed VASP installation. The preparation script is a job generator. Do not use it as a Python package installer.

1. Set `PAW_ROOT` to the local directory containing the standard PBE `Au/POTCAR`, `Ag/POTCAR` and `Cl/POTCAR` files. Run `python setup.py parents --paw "$PAW_ROOT"`. Run the two native relaxations using your cluster's VASP launcher.
2. After convergence, run `python setup.py swaps --paw "$PAW_ROOT"`. This replaces the metal in each relaxed native cell. Run the two new relaxations before continuing.
3. Run `python setup.py dos --paw "$PAW_ROOT"` and run the four static calculations. `python status.py` reports available job and file information.

| Stage | Chain mesh | Rocksalt mesh | Settings |
| --- | --- | --- | --- |
| Relaxation | 8 × 8 × 6 | 10 × 10 × 10 | Full cell and ion relaxation, Gaussian width 0.05 eV |
| Static | 10 × 10 × 8 | 12 × 12 × 12 | Tetrahedron method with Blöchl corrections, orbital projections, 3001 energy samples |

Both stages use Gamma-centered meshes, a 520 eV cutoff and an electronic convergence threshold of 10⁻⁷ eV. The force threshold is 0.01 eV/Å. Check convergence for your own potential versions and numerical settings.

### Using completed calculations instead

Keep the input files `POSCAR`, `INCAR` and `KPOINTS`, and the outputs `CONTCAR`, `OUTCAR`, `OSZICAR` and `vasprun.xml` in each matching directory. The electronic analysis also requires the static `DOSCAR` and `EIGENVAL`. The optional `PROCAR` and `CHGCAR` checks use those files when available. The notebooks compare potential names recorded in the outputs. A missing local `POTCAR` may trigger a parser warning.

Run the environment check and calculation audit, then notebooks 01, 02 and 03 in order. Newly generated workbooks and figures go under `tables/` and `results/`. The archived tables in `data/tables/` stay separate. The repository excludes potential datasets, raw output archives, charge densities, wavefunctions, job scripts and machine-specific logs.

## Supplementary checks

The saved supplementary notebooks compare the main runs with symmetry disabled (`ISYM = -1`), first with unchanged coordinates and then with a 0.020 Å root-mean-square displacement (seed 42). Re-execution requires the separate `nosym/` and `nosym_seed_42/` trees with matching system and stage names and relaxation `EIGENVAL` files. These trees are excluded from the repository. Only the unperturbed AuCl chain had a usable symmetry-off static comparison. The other electronic checks use the final relaxation bands and are labeled separately.

The published analysis is a comparison at the chosen settings. It does not include a phonon calculation, exhaustive structure search or a calculation isolating spin–orbit coupling.
