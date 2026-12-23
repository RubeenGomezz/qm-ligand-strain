"""Bioactive ligand conformational strain and Boltzmann population analysis."""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence

from rdkit import Chem

from .conformers import (
    ConformerRecord,
    formal_charge,
    generate_conformers,
    mmff_singlepoint_h_opt,
    mol_to_xyz,
)
from .orca_runner import HARTREE_TO_KCAL, h_only_opt_block, run_orca_job

R_KCAL_MOL_K = 0.00198720425864083


@dataclass
class StrainSummary:
    name: str
    charge: int
    n_conformers_mmff: int
    n_conformers_xtb: int
    n_conformers_dft: int
    mmff_strain_kcal: float
    xtb_strain_kcal: float
    dft_strain_kcal: float
    ref_strain_kcal: Optional[float]
    risk_category: str
    dft_boltzmann_top1: float


def boltzmann_weights(rel_energies_kcal: Sequence[float], temperature_k: float = 298.15) -> List[float]:
    """Compute normalized Boltzmann populations from relative energies (kcal/mol)."""
    if not rel_energies_kcal:
        return []
    min_e = min(rel_energies_kcal)
    beta = 1.0 / (R_KCAL_MOL_K * temperature_k)
    exps = [math.exp(-(e - min_e) * beta) for e in rel_energies_kcal]
    total = sum(exps)
    return [v / total for v in exps]


def classify_strain_risk(strain_kcal: float) -> str:
    """Standard medicinal chemistry strain thresholds (Perola & Charifson / Peach et al.)."""
    if strain_kcal < 3.0:
        return "LOW (<3 kcal/mol)"
    if strain_kcal <= 5.0:
        return "MODERATE (3-5 kcal/mol)"
    return "HIGH (>5 kcal/mol)"


def run_bioactive_strain_workflow(
    name: str,
    pose_mol: Chem.Mol,
    work_dir: Path,
    num_confs: int = 60,
    max_xtb_confs: int = 10,
    top_dft_confs: int = 4,
    nprocs: int = 4,
    high_level_route: Optional[str] = "wB97X-D4 def2-TZVP CPCM(Water) TightSCF RIJCOSX",
) -> StrainSummary:
    """Compute matched-state bioactive conformational strain across MMFF94s, GFN2-xTB, r2SCAN-3c, and Skala."""
    work_dir.mkdir(parents=True, exist_ok=True)
    chg = formal_charge(pose_mol)

    # 1. Bioactive pose: MMFF94s H-only relaxation
    pose_hopt_mmff, pose_mmff_e = mmff_singlepoint_h_opt(pose_mol, conf_id=0)
    pose_xyz_init = mol_to_xyz(pose_hopt_mmff, conf_id=0, comment=f"{name}_bioactive_pose")

    # 2. Global solution conformer ensemble via RDKit ETKDGv3 + MMFF94s
    _, confs = generate_conformers(
        pose_mol,
        num_confs=num_confs,
        rmsd_thresh=0.5,
        energy_window_kcal=12.0,
        max_keep=max_xtb_confs,
    )
    mmff_min_e = min(c.mmff_energy_kcal for c in confs)
    mmff_strain = pose_mmff_e - mmff_min_e

    # 3. GFN2-xTB (ALPB Water) stage in ORCA 7
    xtb_dir = work_dir / "xtb2_alpb"
    pose_xtb = run_orca_job(
        work_dir=xtb_dir,
        job_name="pose_hopt",
        route="XTB2 Opt ALPB(Water)",
        xyz_text=pose_xyz_init,
        charge=chg,
        nprocs=1,  # xTB is fastest single-rank in ORCA
        extra_blocks=h_only_opt_block(),
    )
    xtb_conf_results = []
    for idx, conf in enumerate(confs):
        res = run_orca_job(
            work_dir=xtb_dir,
            job_name=f"conf_{idx:02d}",
            route="XTB2 Opt ALPB(Water)",
            xyz_text=conf.xyz_block,
            charge=chg,
            nprocs=1,
        )
        xtb_conf_results.append((idx, res))

    xtb_conf_results.sort(key=lambda item: item[1].energy_hartree)
    xtb_min_eh = xtb_conf_results[0][1].energy_hartree
    xtb_strain = (pose_xtb.energy_hartree - xtb_min_eh) * HARTREE_TO_KCAL

    # 4. r2SCAN-3c CPCM(Water) stage on bioactive pose (H-only opt) + top-K xTB conformers
    dft_dir = work_dir / "r2scan3c_cpcm"
    pose_xyz_xtb = pose_xtb.xyz_path.read_text(encoding="utf-8") if pose_xtb.xyz_path else pose_xyz_init
    pose_dft = run_orca_job(
        work_dir=dft_dir,
        job_name="pose_hopt",
        route="r2SCAN-3c Opt CPCM(Water) TightSCF",
        xyz_text=pose_xyz_xtb,
        charge=chg,
        nprocs=nprocs,
        extra_blocks=h_only_opt_block(),
    )

    selected = xtb_conf_results[:top_dft_confs]
    dft_conf_results = []
    for idx, xres in selected:
        c_xyz = xres.xyz_path.read_text(encoding="utf-8") if xres.xyz_path else confs[idx].xyz_block
        dres = run_orca_job(
            work_dir=dft_dir,
            job_name=f"conf_{idx:02d}",
            route="r2SCAN-3c Opt CPCM(Water) TightSCF",
            xyz_text=c_xyz,
            charge=chg,
            nprocs=nprocs,
        )
        dft_conf_results.append((idx, dres))

    dft_conf_results.sort(key=lambda item: item[1].energy_hartree)
    dft_min_eh = dft_conf_results[0][1].energy_hartree
    dft_strain = (pose_dft.energy_hartree - dft_min_eh) * HARTREE_TO_KCAL

    rel_dft_kcal = [(r.energy_hartree - dft_min_eh) * HARTREE_TO_KCAL for _, r in dft_conf_results]
    b_weights = boltzmann_weights(rel_dft_kcal)

    # 5. Optional high-level SP on r2SCAN-3c geometries (default: wB97X-D4/def2-TZVP CPCM(Water))
    ref_strain: Optional[float] = None
    if high_level_route:
        ref_dir = work_dir / "high_level_sp"
        pose_dft_xyz = pose_dft.xyz_path.read_text(encoding="utf-8") if pose_dft.xyz_path else pose_xyz_xtb
        best_idx, best_dres = dft_conf_results[0]
        best_dft_xyz = best_dres.xyz_path.read_text(encoding="utf-8")
        is_skala = "skala" in high_level_route.lower()

        pose_ref = run_orca_job(
            work_dir=ref_dir,
            job_name="pose_sp",
            route=high_level_route,
            xyz_text=pose_dft_xyz,
            charge=chg,
            nprocs=1 if is_skala else nprocs,
            extra_blocks="%method\n  NThreads_Skala 8\nend\n" if is_skala else "",
        )
        best_ref = run_orca_job(
            work_dir=ref_dir,
            job_name=f"conf_{best_idx:02d}_sp",
            route=high_level_route,
            xyz_text=best_dft_xyz,
            charge=chg,
            nprocs=1 if is_skala else nprocs,
            extra_blocks="%method\n  NThreads_Skala 8\nend\n" if is_skala else "",
        )
        ref_strain = (pose_ref.energy_hartree - best_ref.energy_hartree) * HARTREE_TO_KCAL

    return StrainSummary(
        name=name,
        charge=chg,
        n_conformers_mmff=len(confs),
        n_conformers_xtb=len(xtb_conf_results),
        n_conformers_dft=len(dft_conf_results),
        mmff_strain_kcal=mmff_strain,
        xtb_strain_kcal=xtb_strain,
        dft_strain_kcal=dft_strain,
        ref_strain_kcal=ref_strain,
        risk_category=classify_strain_risk(ref_strain if ref_strain is not None else dft_strain),
        dft_boltzmann_top1=b_weights[0] if b_weights else 1.0,
    )
