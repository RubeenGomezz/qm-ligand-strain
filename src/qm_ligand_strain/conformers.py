"""RDKit ETKDGv3 conformer generation, MMFF94s minimization, and RMSD pruning."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional, Tuple

from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign, rdMolDescriptors


@dataclass
class ConformerRecord:
    conf_id: int
    mmff_energy_kcal: float
    xyz_block: str
    mol_block: str


def mol_to_xyz(mol: Chem.Mol, conf_id: int = 0, comment: str = "") -> str:
    """Convert an RDKit conformer to standard XYZ text."""
    conf = mol.GetConformer(conf_id)
    lines = [str(mol.GetNumAtoms()), comment]
    for atom in mol.GetAtoms():
        pos = conf.GetAtomPosition(atom.GetIdx())
        lines.append(f"{atom.GetSymbol():<2s} {pos.x:14.8f} {pos.y:14.8f} {pos.z:14.8f}")
    return "\n".join(lines) + "\n"


def formal_charge(mol: Chem.Mol) -> int:
    return int(Chem.GetFormalCharge(mol))


def generate_conformers(
    smiles_or_mol: str | Chem.Mol,
    num_confs: int = 50,
    rmsd_thresh: float = 0.5,
    energy_window_kcal: float = 12.0,
    max_keep: int = 12,
    random_seed: int = 2026,
) -> Tuple[Chem.Mol, List[ConformerRecord]]:
    """Generate ETKDGv3 conformers, minimize with MMFF94s, and prune by heavy-atom RMSD."""
    if isinstance(smiles_or_mol, str):
        mol = Chem.MolFromSmiles(smiles_or_mol)
        if mol is None:
            raise ValueError(f"Invalid SMILES: {smiles_or_mol}")
        mol = Chem.AddHs(mol)
    else:
        mol = Chem.Mol(smiles_or_mol)
        if not any(a.GetAtomicNum() == 1 for a in mol.GetAtoms()):
            mol = Chem.AddHs(mol, addCoords=True)

    params = AllChem.ETKDGv3()
    params.randomSeed = random_seed
    params.numThreads = 0
    params.pruneRmsThresh = -1.0  # prune manually after MMFF minimization
    cids = list(AllChem.EmbedMultipleConfs(mol, numConfs=num_confs, params=params))
    if not cids:
        params.useRandomCoords = True
        cids = list(AllChem.EmbedMultipleConfs(mol, numConfs=num_confs, params=params))
    if not cids:
        raise RuntimeError("RDKit ETKDGv3 failed to embed any conformers")

    props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94s")
    if props is None:
        raise RuntimeError("MMFF94s parameterization failed for molecule")

    energies: List[Tuple[int, float]] = []
    for cid in cids:
        ff = AllChem.MMFFGetMoleculeForceField(mol, props, confId=cid)
        ff.Minimize(maxIts=500)
        energies.append((cid, float(ff.CalcEnergy())))

    energies.sort(key=lambda x: x[1])
    min_e = energies[0][1]

    # Heavy-atom RMSD pruning (symmetry-aware)
    mol_noh = Chem.RemoveHs(mol)
    kept: List[ConformerRecord] = []
    kept_cids: List[int] = []
    for cid, energy in energies:
        if energy - min_e > energy_window_kcal:
            continue
        is_dup = False
        for kcid in kept_cids:
            rms = rdMolAlign.GetBestRMS(mol_noh, mol_noh, prbId=cid, refId=kcid)
            if rms < rmsd_thresh:
                is_dup = True
                break
        if not is_dup:
            kept_cids.append(cid)
            kept.append(
                ConformerRecord(
                    conf_id=cid,
                    mmff_energy_kcal=energy,
                    xyz_block=mol_to_xyz(mol, cid, comment=f"conf_{cid} MMFF94s={energy:.4f}"),
                    mol_block=Chem.MolToMolBlock(mol, confId=cid),
                )
            )
            if len(kept) >= max_keep:
                break

    return mol, kept


def mmff_singlepoint_h_opt(mol: Chem.Mol, conf_id: int = 0) -> Tuple[Chem.Mol, float]:
    """Optimize only hydrogen positions under MMFF94s (heavy atoms constrained) and return energy."""
    mol_copy = Chem.Mol(mol)
    props = AllChem.MMFFGetMoleculeProperties(mol_copy, mmffVariant="MMFF94s")
    if props is None:
        raise RuntimeError("MMFF94s parameterization failed")
    ff = AllChem.MMFFGetMoleculeForceField(mol_copy, props, confId=conf_id)
    for atom in mol_copy.GetAtoms():
        if atom.GetAtomicNum() > 1:
            ff.MMFFAddPositionConstraint(atom.GetIdx(), 0.0, 1.0e5)
    ff.Minimize(maxIts=500)
    # Re-evaluate unconstrained MMFF energy on the H-relaxed geometry
    ff_eval = AllChem.MMFFGetMoleculeForceField(mol_copy, props, confId=conf_id)
    return mol_copy, float(ff_eval.CalcEnergy())


def save_xyz(xyz_text: str, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(xyz_text, encoding="utf-8")
