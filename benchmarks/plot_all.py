#!/usr/bin/env python3
"""Generate all benchmark figures for the README."""

from pathlib import Path

from qm_ligand_strain.plotting import plot_pdb_strain, plot_torsion_benchmark

ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    plot_torsion_benchmark(
        ROOT / "results" / "torsion_benchmark" / "torsion_profiles.csv",
        ROOT / "results" / "torsion_benchmark" / "torsion_summary.csv",
        ROOT / "figures" / "torsion_pes_benchmark.png",
    )
    plot_pdb_strain(
        ROOT / "results" / "pdb_strain" / "pdb_strain_summary.csv",
        ROOT / "figures" / "pdb_bioactive_strain.png",
    )
    print("Generated figures in", ROOT / "figures")


if __name__ == "__main__":
    main()
