#!/usr/bin/env python3
"""Run 1D relaxed PES torsion benchmark on 3 classic medicinal chemistry fragments."""

from __future__ import annotations

import csv
from pathlib import Path

from rdkit import Chem

from qm_ligand_strain.torsion import run_torsion_scan

ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = ROOT / "results" / "torsion_benchmark"
WORK_DIR = ROOT / "work" / "torsion_benchmark"

# Each fragment has a symmetric phenyl ring, so 0..90 deg (step 15 deg, 7 unique points)
# spans the full unique PES; 105..180 deg are symmetry-equivalent by C2 phenyl rotation.
FRAGMENTS = [
    {
        "name": "benzamide",
        "label": "Benzamide (O=C-C_ar-C_ar)",
        "smiles": "NC(=O)c1ccccc1",
        "smarts": "O=C-c:c",
    },
    {
        "name": "2-phenylpyridine",
        "label": "2-Phenylpyridine (N-C_ar-C_ar-C_ar)",
        "smiles": "c1ccc(-c2ccccn2)cc1",
        "smarts": "n:c-c:c",
    },
    {
        "name": "benzenesulfonamide",
        "label": "Benzenesulfonamide (N-S-C_ar-C_ar)",
        "smiles": "NS(=O)(=O)c1ccccc1",
        "smarts": "N-S-c:c",
    },
]

ANGLES = (0, 15, 30, 45, 60, 75, 90)


def find_dihedral(smiles: str, smarts: str) -> tuple[int, int, int, int]:
    mol = Chem.MolFromSmiles(smiles)
    pat = Chem.MolFromSmarts(smarts)
    match = mol.GetSubstructMatch(pat)
    if len(match) != 4:
        raise RuntimeError(f"SMARTS {smarts} failed to match {smiles}: {match}")
    return tuple(match)


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    all_rows = []
    summary_rows = []

    for frag in FRAGMENTS:
        dih = find_dihedral(frag["smiles"], frag["smarts"])
        print(f"=== Running {frag['label']} | dihedral={dih} ===", flush=True)
        points = run_torsion_scan(
            name=frag["name"],
            smiles=frag["smiles"],
            dihedral_indices=dih,
            work_dir=WORK_DIR / frag["name"],
            angles_deg=ANGLES,
            nprocs=4,
            high_level_route="wB97X-D4 def2-TZVP CPCM(Water) TightSCF RIJCOSX",
        )

        # Save per-fragment CSV and accumulate summary MAE vs wB97X-D4/def2-TZVP CPCM(Water)
        mmff_errs = []
        xtb_errs = []
        dft_errs = []
        for p in points:
            ref_val = p.ref_rel_kcal if p.ref_rel_kcal is not None else p.dft_rel_kcal
            row = {
                "fragment": frag["name"],
                "label": frag["label"],
                "angle_deg": f"{p.angle_deg:.1f}",
                "mmff94s_kcal": f"{p.mmff_rel_kcal:.4f}",
                "xtb2_alpb_kcal": f"{p.xtb_rel_kcal:.4f}",
                "r2scan3c_cpcm_kcal": f"{p.dft_rel_kcal:.4f}",
                "wb97xd4_cpcm_kcal": f"{p.ref_rel_kcal:.4f}" if p.ref_rel_kcal is not None else "",
            }
            all_rows.append(row)
            mmff_errs.append(abs(p.mmff_rel_kcal - ref_val))
            xtb_errs.append(abs(p.xtb_rel_kcal - ref_val))
            dft_errs.append(abs(p.dft_rel_kcal - ref_val))

        summary_rows.append({
            "fragment": frag["name"],
            "label": frag["label"],
            "n_angles": len(points),
            "wb97xd4_barrier_kcal": f"{max(p.ref_rel_kcal for p in points if p.ref_rel_kcal is not None):.3f}",
            "r2scan3c_barrier_kcal": f"{max(p.dft_rel_kcal for p in points):.3f}",
            "xtb2_barrier_kcal": f"{max(p.xtb_rel_kcal for p in points):.3f}",
            "mmff94s_barrier_kcal": f"{max(p.mmff_rel_kcal for p in points):.3f}",
            "mae_mmff_vs_wb97xd4_kcal": f"{sum(mmff_errs)/len(mmff_errs):.3f}",
            "mae_xtb2_vs_wb97xd4_kcal": f"{sum(xtb_errs)/len(xtb_errs):.3f}",
            "mae_r2scan3c_vs_wb97xd4_kcal": f"{sum(dft_errs)/len(dft_errs):.3f}",
        })
        print("  Summary:", summary_rows[-1], flush=True)

    out_csv = RESULTS_DIR / "torsion_profiles.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=all_rows[0].keys())
        w.writeheader()
        w.writerows(all_rows)

    sum_csv = RESULTS_DIR / "torsion_summary.csv"
    with sum_csv.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=summary_rows[0].keys())
        w.writeheader()
        w.writerows(summary_rows)

    print(f"Saved {len(all_rows)} torsion points to {out_csv}")
    print(f"Saved summary to {sum_csv}")


if __name__ == "__main__":
    main()
