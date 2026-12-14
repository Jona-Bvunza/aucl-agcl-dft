# Why do AuCl and AgCl prefer different crystal structures?

A computational materials chemistry project for **CHE 832**. I exchanged gold and silver in two experimentally observed chloride frameworks, relaxed all four models with density functional theory (DFT), and compared their energies, local coordination and electronic states.

**Gold(I) chloride strongly favors chains.** Forcing AuCl into the rocksalt framework costs 85.44 kJ/mol. Putting AgCl into the chain framework costs just 2.96 kJ/mol, even though the chain undergoes a much larger change in shape.

[Read the report (Word)](report/AuCl-AgCl.docx) · [View the numerical results](data/summary.csv) · [Reproduce the comparison](#reproduce-the-comparison)

![The relaxed AuCl and AgCl models. Chains have two chloride neighbours per metal and rocksalt has six.](figures/periodic_cells.png)

## Main results

Each energy penalty is measured from the lower-energy structure **of the same compound**. The band gaps are calculated values for the sampled reciprocal-space grids.

| Model | Chlorides per metal | Metal–Cl distance (Å) | Penalty (kJ/mol) | Band gap (eV) |
| --- | ---: | ---: | ---: | ---: |
| AuCl chain | 2 | 2.316 | 0.00 | 1.954 |
| AuCl rocksalt | 6 | 2.796 | 85.44 | 0.000 |
| AgCl chain | 2 | 2.370 | 2.96 | 2.514 |
| AgCl rocksalt | 6 | 2.803 | 0.00 | 0.919 |

### The larger lattice change costs less energy

When silver replaces gold in the chain, the angle at the bridging chloride narrows from 101.70° to 90.29°. The two in-plane lattice parameters contract by 6.45% and the third expands by 13.61%. When gold replaces silver in rocksalt, the cell contracts by just 0.26% along each axis. Lattice deformation alone cannot explain the difference in energy penalties.

![Linear and octahedral coordination around Au and Ag, and the bridging chloride angles in the chains](figures/local_environments.png)

### Only rocksalt AuCl loses its calculated band gap

The calculated AuCl rocksalt bands overlap. In AgCl the gap remains open in both frameworks and is larger in the higher-energy chain. A wider gap therefore does not consistently predict the preferred structure.

![Total and orbital-projected electronic densities of states in all four models](figures/report_pdos.png)

The gray area shows the total density of states per formula unit. The curves show orbital contributions, with M denoting Au or Ag. Each panel sets its Fermi energy to zero. Gaussian broadening (standard deviation 0.10 eV) is used for display. The gap values come from the energy eigenvalues.

## Reproduce the comparison

**Quick check with Python 3.11** · No external packages or VASP installation are needed.

```bash
git clone https://github.com/Jona-Bvunza/aucl-agcl-dft.git
cd aucl-agcl-dft
python verify_results.py
```

The [verification script](verify_results.py) reads the [small calculation files](data/runs/), recomputes the normalized energies and penalties, counts periodic neighbours, and checks the band separations against the [summary](data/summary.csv). Small differences in the last digits reflect the output files' printed precision.

### Explore the notebooks

The notebooks include saved results for reading on GitHub. **Full re-execution requires additional VASP outputs.** The [reproduction guide](REPRODUCING.md) explains how to set up the environment, prepare calculations, and supply those files.

| Notebook | Question |
| --- | --- |
| [Environment check](00_environment_check.ipynb) | Are the numerical, structure and plotting tools available? |
| [Calculation audit](CHE832_AuCl_AgCl_Analysis.ipynb) | Did the eight calculations converge and use compatible settings? |
| [01 · Energetics](01_Energetics.ipynb) | How costly is switching frameworks? |
| [02 · Structure](02_Structural_Analysis.ipynb) | How does the coordination environment adjust? |
| [03 · Electronic properties](03_Electronic_Properties.ipynb) | Which orbitals contribute near the band edges? |
| [Symmetry disabled](Supplement_Symmetry_Check.ipynb) · [Displaced atoms](Supplement_Symmetry_Seed_42.ipynb) | Does the energy ordering survive a change in the starting conditions? |

[Optimized crystal structures](data/structures/) · [Numerical spectra](data/dos/) · [Detailed workbooks](data/tables/) · [Figures](figures/)

## Calculation scope

The primary calculations use the Vienna Ab initio Simulation Package (VASP), the Perdew–Burke–Ernzerhof functional, projector augmented-wave potentials and a 520 eV plane-wave cutoff. The models are non-spin-polarized, without explicit spin–orbit coupling. Starting structures come from the Materials Project entries [AuCl, mp-32780](https://next-gen.materialsproject.org/materials/mp-32780) and [AgCl, mp-22922](https://next-gen.materialsproject.org/materials/mp-22922).

The two symmetry checks retained the coordination and relaxation energy ordering. Some static calculations are incomplete or unavailable for those checks. The results compare two frameworks per compound, and do not establish dynamical stability or isolate a relativistic contribution. The predicted metallic state of rocksalt AuCl merits further testing with denser sampling and alternative electronic methods.
