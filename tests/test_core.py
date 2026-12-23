"""Unit tests for core conformer, Boltzmann, and ORCA output parsing utilities."""

from pathlib import Path

import pytest

from qm_ligand_strain.conformers import generate_conformers, mmff_singlepoint_h_opt
from qm_ligand_strain.orca_runner import parse_orca_output
from qm_ligand_strain.strain import boltzmann_weights, classify_strain_risk


def test_boltzmann_weights_sum_to_one():
    w = boltzmann_weights([0.0, 0.592, 2.0])
    assert pytest.approx(sum(w), rel=1e-9) == 1.0
    assert w[0] > w[1] > w[2]


def test_strain_risk_thresholds():
    assert classify_strain_risk(1.2).startswith("LOW")
    assert classify_strain_risk(3.5).startswith("MODERATE")
    assert classify_strain_risk(6.1).startswith("HIGH")


def test_rdkit_conformer_generation_ibuprofen():
    mol, confs = generate_conformers("CC(C)Cc1ccc(C(C)C(=O)[O-])cc1", num_confs=20, max_keep=6)
    assert len(confs) >= 1
    assert all(c.xyz_block.splitlines()[0].isdigit() for c in confs)
    _, e = mmff_singlepoint_h_opt(mol, conf_id=confs[0].conf_id)
    assert isinstance(e, float)


def test_parse_orca_output(tmp_path: Path):
    out = tmp_path / "sample.out"
    out.write_text(
        "FINAL SINGLE POINT ENERGY      -76.429756005529\n"
        "                             ****ORCA TERMINATED NORMALLY****\n",
        encoding="utf-8",
    )
    e, ok = parse_orca_output(out)
    assert ok is True
    assert pytest.approx(e, abs=1e-12) == -76.429756005529
