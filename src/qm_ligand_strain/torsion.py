"""1D relaxed PES torsion profiler comparing MMFF94s, GFN2-xTB, r2SCAN-3c, and Skala."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional, Sequence, Tuple

from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms

from .conformers import formal_charge, mol_to_xyz
from .orca_runner import HARTREE_TO_KCAL, dihedral_constraint_block, run_orca_job


@dataclass
class TorsionPoint:
    angle_deg: float
    mmff_rel_kcal: float
    xtb_rel_kcal: float
    dft_rel_kcal: float
    ref_rel_kcal: Optional[float]


def run_torsion_scan(
    name: str,
    smiles: str,
    dihedral_indices: Sequence[int],
    work_dir: Path,
    angles_deg: Sequence[float] = tuple(range(0, 181, 15)),
    nprocs: int = 4,
    high_level_route: Optional[str] = "wB97X-D4 def2-TZVP CPCM(Water) TightSCF RIJCOSX",
) -> List[TorsionPoint]:
    """Run relaxed 1D torsion scan across MMFF94s, GFN2-xTB(ALPB), r2SCAN-3c(CPCM), and high-level SP."""
    work_dir.mkdir(parents=True, exist_ok=True)
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = 2026
    AllChem.EmbedMolecule(mol, params)
    props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94s")
    AllChem.MMFFOptimizeMolecule(mol, mmffVariant="MMFF94s")

    chg = formal_charge(mol)
    i, j, k, l = dihedral_indices

    mmff_raw: List[float] = []
    xtb_raw: List[float] = []
    dft_raw: List[float] = []
    ref_raw: List[Optional[float]] = []

    xtb_dir = work_dir / "xtb2_alpb"
    dft_dir = work_dir / "r2scan3c_cpcm"
    ref_dir = work_dir / "high_level_sp"

    for angle in angles_deg:
        # 1. MMFF94s constrained minimization
        m_step = Chem.Mol(mol)
        conf = m_step.GetConformer(0)
        rdMolTransforms.SetDihedralDeg(conf, i, j, k, l, float(angle))
        ff = AllChem.MMFFGetMoleculeForceField(m_step, props, confId=0)
        ff.MMFFAddTorsionConstraint(i, j, k, l, False, float(angle), float(angle), 1.0e4)
        ff.Minimize(maxIts=500)
        ff_eval = AllChem.MMFFGetMoleculeForceField(m_step, props, confId=0)
        mmff_raw.append(float(ff_eval.CalcEnergy()))
        xyz_mmff = mol_to_xyz(m_step, 0, comment=f"{name} angle={angle}")

        # 2. ORCA GFN2-xTB ALPB(Water) constrained opt
        cblock = dihedral_constraint_block(dihedral_indices, float(angle))
        xres = run_orca_job(
            work_dir=xtb_dir,
            job_name=f"ang_{int(angle):03d}",
            route="XTB2 Opt ALPB(Water)",
            xyz_text=xyz_mmff,
            charge=chg,
            nprocs=1,
            extra_blocks=cblock,
        )
        xtb_raw.append(xres.energy_hartree)
        xyz_xtb = xres.xyz_path.read_text(encoding="utf-8") if xres.xyz_path else xyz_mmff

        # 3. ORCA r2SCAN-3c CPCM(Water) constrained opt
        dres = run_orca_job(
            work_dir=dft_dir,
            job_name=f"ang_{int(angle):03d}",
            route="r2SCAN-3c Opt CPCM(Water) TightSCF",
            xyz_text=xyz_xtb,
            charge=chg,
            nprocs=nprocs,
            extra_blocks=cblock,
        )
        dft_raw.append(dres.energy_hartree)
        xyz_dft = dres.xyz_path.read_text(encoding="utf-8") if dres.xyz_path else xyz_xtb

        # 4. Optional high-level single-point (default: wB97X-D4/def2-TZVP CPCM(Water))
        if high_level_route:
            is_skala = "skala" in high_level_route.lower()
            sres = run_orca_job(
                work_dir=ref_dir,
                job_name=f"ang_{int(angle):03d}",
                route=high_level_route,
                xyz_text=xyz_dft,
                charge=chg,
                nprocs=1 if is_skala else nprocs,
                extra_blocks="%method\n  NThreads_Skala 8\nend\n" if is_skala else "",
            )
            ref_raw.append(sres.energy_hartree)
        else:
            ref_raw.append(None)

    min_mmff = min(mmff_raw)
    min_xtb = min(xtb_raw)
    min_dft = min(dft_raw)
    min_ref = min(v for v in ref_raw if v is not None) if high_level_route else None

    points: List[TorsionPoint] = []
    for idx, angle in enumerate(angles_deg):
        r_rel = (
            (ref_raw[idx] - min_ref) * HARTREE_TO_KCAL
            if (high_level_route and ref_raw[idx] is not None and min_ref is not None)
            else None
        )
        points.append(
            TorsionPoint(
                angle_deg=float(angle),
                mmff_rel_kcal=mmff_raw[idx] - min_mmff,
                xtb_rel_kcal=(xtb_raw[idx] - min_xtb) * HARTREE_TO_KCAL,
                dft_rel_kcal=(dft_raw[idx] - min_dft) * HARTREE_TO_KCAL,
                ref_rel_kcal=r_rel,
            )
        )
    return points
