"""Check the four published models from small VASP outputs with Python 3.11.

This is a cross-check for the specific cells in data/runs, not a general VASP parser.
The complete analysis and convergence checks are in the Jupyter notebooks.
"""
import csv
import itertools
import math
import re
from pathlib import Path
from statistics import mean

DATA = Path(__file__).resolve().parent / "data"
EV_TO_KJ_MOL = 96.48533212
SYSTEMS = ("AuCl_chain", "AuCl_rocksalt", "AgCl_chain", "AgCl_rocksalt")


def check(actual, expected, tolerance, field):
    if not math.isclose(actual, float(expected), abs_tol=tolerance, rel_tol=0):
        raise ValueError(f"{field}: found {actual}, expected {expected}")


def structure(path, metal):
    """Measure the first chloride shell in these orthogonal conventional cells."""
    lines = path.read_text(encoding="utf-8").splitlines()
    lattice = [list(map(float, line.split())) for line in lines[2:5]]
    if float(lines[1]) != 1 or not lines[7].lower().startswith("direct"):
        raise ValueError(f"Expected unit scale and direct coordinates in {path}")
    if any(abs(lattice[i][j]) > 1e-7 for i in range(3) for j in range(3) if i != j):
        raise ValueError(f"Expected an axis-aligned cell in {path}")
    lengths = [lattice[i][i] for i in range(3)]
    z, n_cl = map(int, lines[6].split())
    if lines[5].split() != [metal, "Cl"] or z != n_cl or z < 1:
        raise ValueError(f"Unexpected composition in {path}")
    sites = [tuple(float(t) % 1 for t in line.split()[:3]) for line in lines[8:8 + 2*z]]
    if len(sites) != 2*z or any(len(site) != 3 for site in sites):
        raise ValueError(f"Missing coordinates in {path}")

    # Multiple images of one chloride can be distinct neighbours in rocksalt.
    shifts = list(itertools.product((-1, 0, 1), repeat=3))
    counts, bonds = set(), []
    for atom in sites[:z]:
        distances = [
            math.hypot(*((b - a + n)*length for a, b, n, length
                         in zip(atom, chloride, shift, lengths)))
            for chloride in sites[z:] for shift in shifts
        ]
        if any(3.0 <= d <= 3.4 for d in distances):
            raise ValueError(f"Reassess the 3.2 angstrom shell cutoff in {path}")
        shell = [d for d in distances if d < 3.2]
        counts.add(len(shell))
        bonds.extend(shell)
    if len(counts) != 1 or not bonds:
        raise ValueError(f"Inconsistent coordination in {path}")
    return z, math.prod(lengths)/z, counts.pop(), mean(bonds)


def separation(path):
    """Signed indirect separation for the even-electron, spin-unpolarized runs."""
    with path.open(encoding="utf-8") as stream:
        if int(next(stream).split()[-1]) != 1:
            raise ValueError("Expected one spin channel")
        for _ in range(4):
            next(stream)
        electrons, nk, nb = map(int, next(stream).split())
        n = electrons // 2
        if electrons % 2 or not 0 < n < nb or nk < 1:
            raise ValueError("Unexpected band filling")
        records = (line.split() for line in stream if line.strip())
        lower, upper = [], []
        for _ in range(nk):
            if len(next(records)) != 4:
                raise ValueError("Invalid k-point record")
            for index in range(1, nb + 1):
                band, energy, occupation = next(records)
                if int(band) != index:
                    raise ValueError(f"Missing band {index}")
                if index == n:
                    lower.append(float(energy))
                elif index == n + 1:
                    upper.append(float(energy))
    return min(upper) - max(lower)


def main():
    with (DATA/"summary.csv").open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    if sorted(row["system"] for row in rows) != sorted(SYSTEMS):
        raise ValueError("Expected exactly four models")

    results = {}
    for row in rows:
        system = row["system"]
        path = DATA/"runs"/system
        z, volume, cn, distance = structure(path/"relax"/"CONTCAR", system[:2])
        static = (path/"dos"/"OSZICAR").read_text(encoding="utf-8")
        energy = float(re.findall(r"E0=\s*(\S+)", static)[-1])
        signed = separation(path/"dos"/"EIGENVAL")
        # OSZICAR and EIGENVAL have different print precision from the XML export.
        for field, value, tol in [
            ("formula_units", z, 0), ("volume_A3_per_formula_unit", volume, 2e-6),
            ("coordination", cn, 0), ("mean_metal_Cl_A", distance, 2e-6),
            ("static_energy_eV_per_cell", energy, 1e-5),
            ("static_energy_eV_per_formula_unit", energy/z, 2e-6),
            ("band_gap_eV", max(0, signed), 2.1e-4),
            ("band_overlap_eV", max(0, -signed), 2.1e-4),
        ]:
            check(value, row[field], tol, f"{system} {field}")
        results[system] = (energy/z, cn, distance, signed)

    print("System           E0 (eV/pair)   kJ/mol    Cl count   bond (A)   gap (eV)")
    for row in rows:
        system = row["system"]
        energy, cn, distance, signed = results[system]
        compound = system.split("_")[0]
        lowest = min(results[f"{compound}_{phase}"][0] for phase in ("chain", "rocksalt"))
        penalty = (energy - lowest) * EV_TO_KJ_MOL
        check(penalty, row["penalty_kJ_per_mol"], 0.0004, f"{system} penalty")
        print(f"{system:<16} {energy:12.6f} {penalty:8.2f} {cn:10d} {distance:10.3f} {max(0,signed):10.3f}")
    print("All four models agree with data/summary.csv within print precision.")


if __name__ == "__main__":
    main()
