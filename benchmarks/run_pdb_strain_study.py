#!/usr/bin/env python3
"""Run bioactive conformational strain study on 3 real crystal drug poses from RCSB PDB."""

from __future__ import annotations

import csv
from dataclasses import asdict
from pathlib import Path

import requests
from rdkit import Chem
from rdkit.Chem import AllChem

from qm_ligand_strain.strain import run_bioactive_strain_workflow

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data" / "pdb_ligands"
RESULTS_DIR = ROOT / "results" / "pdb_strain"
WORK_DIR = ROOT / "work" / "pdb_strain"

# Curated crystal ligands from RCSB PDB with physiological protonation state at pH 7.4
CASES = [
    {
        "name": "ibuprofen_1eqg",
        "drug": "Ibuprofen",
        "pdb_id": "1EQG",
        "resname": "IBP",
        "chain": "A",
        "target": "COX-1",
        "smiles_ph74": "CC(C)Cc1ccc([C@@H](C)C(=O)[O-])cc1",
    },
    {
        "name": "naproxen_3nt1",
        "drug": "Naproxen",
        "pdb_id": "3NT1",
        "resname": "NPS",
        "chain": "A",
        "target": "COX-2",
        "smiles_ph74": "COc1ccc2cc([C@@H](C)C(=O)[O-])ccc2c1",
    },
    {
        "name": "celecoxib_3ln1",
        "drug": "Celecoxib",
        "pdb_id": "3LN1",
        "resname": "CEL",
        "chain": "A",
        "target": "COX-2",
        "smiles_ph74": "Cc1ccc(-c2cc(C(F)(F)F)nn2-c2ccc(S(N)(=O)=O)cc2)cc1",
        "top_dft_confs": 1,  # all 4 xTB conformers lie within 0.11 kcal/mol (rigid tri-aryl core)
    },
]


def fetch_crystal_ligand_pose(case: dict) -> Chem.Mol:
    """Download PDB file from RCSB, extract ligand HETATM block, assign pH 7.4 bond orders & add H."""
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    sdf_path = DATA_DIR / f"{case['name']}_ph74.sdf"
    if sdf_path.exists():
        mol = Chem.SDMolSupplier(str(sdf_path), removeHs=False)[0]
        if mol is not None:
            return mol

    pdb_path = DATA_DIR / f"{case['pdb_id']}.pdb"
    if not pdb_path.exists():
        url = f"https://files.rcsb.org/download/{case['pdb_id']}.pdb"
        resp = requests.get(url, timeout=30)
        resp.raise_for_status()
        pdb_path.write_text(resp.text, encoding="utf-8")

    # Extract first matching residue instance in target chain
    het_lines = []
    target_resseq = None
    for line in pdb_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("HETATM") and line[17:20].strip() == case["resname"]:
            chain = line[21].strip()
            if case["chain"] and chain != case["chain"]:
                continue
            resseq = line[22:26].strip()
            if target_resseq is None:
                target_resseq = resseq
            if resseq == target_resseq:
                # Skip alternate locations other than ' ' or 'A'
                altloc = line[16]
                if altloc in (" ", "A"):
                    het_lines.append(line)

    if not het_lines:
        raise RuntimeError(f"Ligand {case['resname']} not found in {case['pdb_id']} chain {case['chain']}")

    pdb_block = "\n".join(het_lines) + "\nEND\n"
    raw_mol = Chem.MolFromPDBBlock(pdb_block, sanitize=False, removeHs=True)
    if raw_mol is None:
        raise RuntimeError(f"RDKit failed to parse HETATM block for {case['name']}")

    template = Chem.MolFromSmiles(case["smiles_ph74"])
    mol = AllChem.AssignBondOrdersFromTemplate(template, raw_mol)
    Chem.SanitizeMol(mol)
    mol = Chem.AddHs(mol, addCoords=True)
    mol.SetProp("_Name", case["name"])

    writer = Chem.SDWriter(str(sdf_path))
    writer.write(mol)
    writer.close()
    return mol


def main() -> None:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    rows = []

    for case in CASES:
        print(f"=== Running bioactive strain: {case['drug']} ({case['pdb_id']}:{case['resname']}) ===", flush=True)
        pose_mol = fetch_crystal_ligand_pose(case)
        summary = run_bioactive_strain_workflow(
            name=case["name"],
            pose_mol=pose_mol,
            work_dir=WORK_DIR / case["name"],
            num_confs=60,
            max_xtb_confs=8,
            top_dft_confs=case.get("top_dft_confs", 3),
            nprocs=4,
            high_level_route="wB97X-D4 def2-TZVP CPCM(Water) TightSCF RIJCOSX",
        )
        row = {
            "drug": case["drug"],
            "pdb_id": case["pdb_id"],
            "resname": case["resname"],
            "target": case["target"],
            **asdict(summary),
        }
        rows.append(row)
        print("  Result:", row, flush=True)

    out_csv = RESULTS_DIR / "pdb_strain_summary.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)

    print(f"Saved PDB bioactive strain summary to {out_csv}")


if __name__ == "__main__":
    main()
