"""Prepare conventional-cell VASP jobs. Run from any directory."""
import argparse
import re
from pathlib import Path

root = Path(__file__).resolve().parent
models = {
    "AuCl_chain": ("Au", "chain", None),
    "AgCl_rocksalt": ("Ag", "rocksalt", None),
    "AgCl_chain": ("Ag", "chain", "AuCl_chain"),
    "AuCl_rocksalt": ("Au", "rocksalt", "AgCl_rocksalt"),
}

def structure(path, metal, phase, replace=None):
    lines = path.read_text().splitlines()
    names = lines[5].split()
    counts = [int(x) for x in lines[6].split()]
    z = 8 if phase == "chain" else 4
    if set(names) != {replace or metal, "Cl"} or counts != [z, z]:
        raise ValueError(f"{path}: expected conventional {phase}, {z} metal + {z} Cl")
    if replace:
        names = [metal if x == replace else x for x in names]
    lines[0] = f"{metal}Cl {phase} conventional"
    lines[5] = " ".join(names)
    return "\n".join(lines)+"\n", names

def completed(directory):
    if "reached required accuracy" not in (directory/"OUTCAR").read_text(errors="replace"):
        raise ValueError(f"Relaxation incomplete: {directory}")
    return directory/"CONTCAR"

def make(name, stage, args):
    metal, phase, parent = models[name]
    if stage == "dos":
        source = completed(root/name/"relax")
        replace = None
    elif parent:
        source = completed(root/parent/"relax")
        replace = models[parent][0]
    else:
        source = root/"parents"/(name+".vasp")
        replace = None
    pos, names = structure(source, metal, phase, replace)
    pot = b""
    for element in names:
        part = (args.paw/element/"POTCAR").read_bytes()
        titles = re.findall(rb"TITEL\s*=\s*PAW_PBE\s+(\S+)", part)
        if titles != [element.encode()]:
            raise ValueError(f"Expected standard PAW_PBE {element}: check POTCAR")
        pot += part.rstrip()+b"\n"
    mesh = ((8,8,6) if phase=="chain" else (10,10,10)) if stage=="relax" else ((10,10,8) if phase=="chain" else (12,12,12))
    common = f"SYSTEM = {name} {stage}\nGGA = PE\nENCUT = {args.cutoff}\nPREC = Accurate\nEDIFF = 1E-7\nLREAL = .FALSE.\nISPIN = 1\nISYM = 2\nALGO = Normal\nNELM = 120\nISTART = 0\nICHARG = 2\nLWAVE = .FALSE.\n"
    control = ("IBRION = 2\nISIF = 3\nNSW = 100\nEDIFFG = -0.01\nISMEAR = 0\nSIGMA = 0.05\nLCHARG = .FALSE.\n" if stage=="relax" else "IBRION = -1\nNSW = 0\nISMEAR = -5\nLORBIT = 11\nNEDOS = 3001\nLCHARG = .TRUE.\n")
    files = {"POSCAR":pos.encode(),"POTCAR":pot,"INCAR":(common+control).encode(),
             "KPOINTS":("Regular mesh\n0\nGamma\n"+" ".join(map(str,mesh))+"\n0 0 0\n").encode()}
    dest = root/name/stage
    if dest.exists():
        if all((dest/k).is_file() and (dest/k).read_bytes()==v for k,v in files.items()):
            print("Already prepared", dest); return
        raise ValueError(f"Existing directory differs: {dest}. Use a fresh project copy for changed settings.")
    dest.mkdir(parents=True)
    for k,v in files.items():
        (dest/k).write_bytes(v)
    print("Prepared", dest)

if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",choices=["parents","swaps","dos"])
    p.add_argument("--paw",required=True,type=Path,help="directory containing Au/, Ag/, Cl/ PAW-PBE POTCARs")
    p.add_argument("--cutoff",type=int,default=520)
    p.add_argument("--model",choices=models,help="prepare one eligible model")
    args=p.parse_args()
    chosen=[n for n,(_,_,parent) in models.items() if args.stage=="dos" or bool(parent)==(args.stage=="swaps")]
    if args.model and args.model not in chosen: p.error("model does not match stage")
    for name in ([args.model] if args.model else chosen):
        make(name,"dos" if args.stage=="dos" else "relax",args)
