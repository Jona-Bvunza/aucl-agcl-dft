#!/usr/bin/env python3
"""Show the eight CHE832 VASP jobs. Run from the project root."""
import getpass
from pathlib import Path
import re
import subprocess
import sys

MODELS = ("AuCl_chain", "AgCl_rocksalt", "AgCl_chain", "AuCl_rocksalt")
INPUTS = ("POSCAR", "POTCAR", "INCAR", "KPOINTS")


def nonempty(path):
    return path.is_file() and path.stat().st_size > 0


def queue():
    jobs = {}
    try:
        result = subprocess.run(
            ["squeue", "-h", "-u", getpass.getuser(), "-o", "%i|%T|%Z"],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True,
            check=True, timeout=15,
        )
    except (OSError, subprocess.SubprocessError) as exc:
        print("Slurm queue unavailable. Showing file evidence only.", exc, file=sys.stderr)
        return jobs
    for line in result.stdout.splitlines():
        fields = line.split("|", 2)
        if len(fields) == 3:
            job, state, directory = fields
            jobs.setdefault(Path(directory.strip()).resolve(), []).append((job, state))
    return jobs


def progress(directory):
    path = directory / "OSZICAR"
    step = energy = "-"
    if nonempty(path):
        with path.open(errors="replace") as stream:
            for line in stream:
                match = re.match(r"\s*(\d+)\s+F=.*?\sE0=\s*([-+\d.Ee]+)", line)
                if match:
                    step, energy = match.groups()
    return step, energy


def file_status(directory, stage):
    out = directory / "OUTCAR"
    if not nonempty(out):
        if not directory.is_dir():
            return "Not prepared"
        missing = [name for name in INPUTS if not nonempty(directory / name)]
        return "Missing " + ",".join(missing) if missing else "Inputs ready"
    ionic = electronic = ended = False
    with out.open(errors="replace") as stream:
        for line in stream:
            if "Iteration" in line and re.search(r"Iteration\s+\d+\(", line):
                electronic = False
            if "aborting loop because EDIFF is reached" in line:
                electronic = True
            if "reached required accuracy" in line:
                ionic = True
            if "General timing and accounting" in line:
                ended = True
    if stage == "relax" and ionic and nonempty(directory / "CONTCAR"):
        return "Converged"
    if ended and stage == "dos" and electronic and nonempty(directory / "DOSCAR"):
        return "DOS complete"
    return "Ended: check output" if ended else "Partial output"


def main():
    root = Path.cwd()
    if not any((root / name).is_dir() for name in MODELS) and not (root / "parents").is_dir():
        sys.exit("Run from the CHE832_project directory.")
    jobs = queue()
    print("{:<15} {:<6} {:<24} {:>5} {:>16}  {}".format(
        "Structure", "Stage", "File status", "Step", "Last E0 (eV/cell)", "Slurm job / state"))
    for stage in ("relax", "dos"):
        for model in MODELS:
            directory = root / model / stage
            step, energy = progress(directory)
            active = ", ".join(" ".join(pair) for pair in jobs.get(directory.resolve(), []))
            print("{:<15} {:<6} {:<24} {:>5} {:>16}  {}".format(
                model, stage, file_status(directory, stage), step, energy, active or "-"))


if __name__ == "__main__":
    main()
