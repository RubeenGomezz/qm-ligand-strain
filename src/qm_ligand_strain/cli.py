"""Command-line interface for qm-ligand-strain."""

from __future__ import annotations

import argparse
import json
from dataclasses import asdict
from pathlib import Path

from rdkit import Chem

from .strain import run_bioactive_strain_workflow
from .torsion import run_torsion_scan


def main() -> None:
    parser = argparse.ArgumentParser(
        prog="qm-strain",
        description="QM/ML-accelerated bioactive ligand conformational strain & torsion profiler.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_strain = sub.add_parser("strain", help="Compute bioactive ligand conformational strain from an SDF/MOL pose.")
    p_strain.add_argument("--sdf", required=True, type=Path, help="Input 3D bioactive pose (.sdf or .mol, with explicit H).")
    p_strain.add_argument("--name", required=True, help="Ligand label.")
    p_strain.add_argument("--workdir", type=Path, default=Path("work_strain"), help="Scratch/output directory.")
    p_strain.add_argument("--nprocs", type=int, default=4, help="ORCA CPU processes for DFT.")
    p_strain.add_argument(
        "--high-level",
        choices=["wb97xd4", "skala", "none"],
        default="wb97xd4",
        help="High-level single-point refinement on r2SCAN-3c geometries.",
    )

    p_tor = sub.add_parser("torsion", help="Run 1D relaxed PES torsion scan (MMFF94s vs xTB vs r2SCAN-3c vs wB97X-D4/Skala).")
    p_tor.add_argument("--smiles", required=True, help="Input SMILES.")
    p_tor.add_argument("--name", required=True, help="Fragment label.")
    p_tor.add_argument("--dihedral", required=True, help="Comma-separated 0-based atom indices i,j,k,l.")
    p_tor.add_argument("--workdir", type=Path, default=Path("work_torsion"), help="Scratch/output directory.")
    p_tor.add_argument("--step", type=int, default=15, help="Dihedral step size in degrees (0..180).")
    p_tor.add_argument("--nprocs", type=int, default=4, help="ORCA CPU processes for DFT.")
    p_tor.add_argument(
        "--high-level",
        choices=["wb97xd4", "skala", "none"],
        default="wb97xd4",
        help="High-level single-point evaluation on r2SCAN-3c geometries.",
    )

    args = parser.parse_args()
    route_map = {
        "wb97xd4": "wB97X-D4 def2-TZVP CPCM(Water) TightSCF RIJCOSX",
        "skala": "Skala def2-TZVP CPCM(Water) TightSCF DEFGRID3",
        "none": None,
    }
    hl_route = route_map[args.high_level]

    if args.command == "strain":
        suppl = Chem.SDMolSupplier(str(args.sdf), removeHs=False)
        mol = suppl[0] if len(suppl) > 0 else None
        if mol is None:
            raise SystemExit(f"Could not read 3D molecule from {args.sdf}")
        summary = run_bioactive_strain_workflow(
            name=args.name,
            pose_mol=mol,
            work_dir=args.workdir,
            nprocs=args.nprocs,
            high_level_route=hl_route,
        )
        print(json.dumps(asdict(summary), indent=2))

    elif args.command == "torsion":
        dih = [int(x) for x in args.dihedral.split(",")]
        if len(dih) != 4:
            raise SystemExit("--dihedral must contain exactly 4 comma-separated 0-based indices")
        points = run_torsion_scan(
            name=args.name,
            smiles=args.smiles,
            dihedral_indices=dih,
            work_dir=args.workdir,
            angles_deg=tuple(range(0, 181, args.step)),
            nprocs=args.nprocs,
            high_level_route=hl_route,
        )
        print(json.dumps([asdict(p) for p in points], indent=2))


if __name__ == "__main__":
    main()
