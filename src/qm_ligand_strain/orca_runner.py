"""ORCA 7.0.0 execution wrapper for GFN2-xTB, r2SCAN-3c, and Skala 1.1."""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Optional, Sequence, Tuple

HARTREE_TO_KCAL = 627.5094740631

DEFAULT_ORCA_BIN = os.environ.get(
    "ORCA7_BIN",
    "/opt/orca/orca_7_0_0_linux_x86-64_shared_openmpi418/orca",
)
DEFAULT_LIBTORCH_LIB = os.environ.get(
    "ORCA_SKALA_LIBTORCH",
    "/opt/orca/skala-libtorch-2.12.1/libtorch/lib",
)


@dataclass
class OrcaResult:
    energy_hartree: float
    converged: bool
    runtime_seconds: float
    xyz_path: Optional[Path]
    out_path: Path


def _build_env() -> dict:
    env = os.environ.copy()
    orca_dir = str(Path(DEFAULT_ORCA_BIN).parent)
    env["PATH"] = f"{orca_dir}:{env.get('PATH', '')}"
    env["OMPI_ALLOW_RUN_AS_ROOT"] = "1"
    env["OMPI_ALLOW_RUN_AS_ROOT_CONFIRM"] = "1"
    if Path(DEFAULT_LIBTORCH_LIB).exists():
        ld = env.get("LD_LIBRARY_PATH", "")
        if DEFAULT_LIBTORCH_LIB not in ld:
            env["LD_LIBRARY_PATH"] = f"{DEFAULT_LIBTORCH_LIB}:{ld}" if ld else DEFAULT_LIBTORCH_LIB
    return env


def parse_orca_output(out_path: Path) -> Tuple[Optional[float], bool]:
    """Extract final single-point energy (Eh) and normal termination status from ORCA output."""
    text = out_path.read_text(encoding="utf-8", errors="replace")
    terminated = "****ORCA TERMINATED NORMALLY****" in text
    matches = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", text)
    energy = float(matches[-1]) if matches else None
    return energy, terminated


def xyz_to_coord_lines(xyz_text: str) -> str:
    lines = [l.strip() for l in xyz_text.strip().splitlines() if l.strip()]
    natoms = int(lines[0])
    return "\n".join(lines[2 : 2 + natoms])


def run_orca_job(
    work_dir: Path,
    job_name: str,
    route: str,
    xyz_text: str,
    charge: int = 0,
    multiplicity: int = 1,
    nprocs: int = 4,
    extra_blocks: str = "",
    reuse_existing: bool = True,
) -> OrcaResult:
    """Write an ORCA 7 input file, execute it, and parse energy & optimized XYZ."""
    work_dir.mkdir(parents=True, exist_ok=True)
    inp_path = work_dir / f"{job_name}.inp"
    out_path = work_dir / f"{job_name}.out"
    xyz_out = work_dir / f"{job_name}.xyz"

    if reuse_existing and out_path.exists():
        energy, ok = parse_orca_output(out_path)
        if ok and energy is not None:
            return OrcaResult(
                energy_hartree=energy,
                converged=True,
                runtime_seconds=0.0,
                xyz_path=xyz_out if xyz_out.exists() else None,
                out_path=out_path,
            )

    coords = xyz_to_coord_lines(xyz_text)
    pal_block = f"%pal\n  nprocs {nprocs}\nend\n" if nprocs > 1 else ""
    inp_content = (
        f"! {route}\n"
        f"{pal_block}"
        f"{extra_blocks}"
        f"* xyz {charge} {multiplicity}\n"
        f"{coords}\n"
        f"*\n"
    )
    inp_path.write_text(inp_content, encoding="utf-8")

    t0 = time.monotonic()
    # Stage scratch on fast native Linux /tmp to avoid 10-20x I/O slowdown on WSL /mnt/* or NFS
    with tempfile.TemporaryDirectory(prefix=f"orca_{job_name}_") as scratch:
        scratch_dir = Path(scratch)
        scratch_inp = scratch_dir / inp_path.name
        scratch_out = scratch_dir / out_path.name
        scratch_xyz = scratch_dir / xyz_out.name
        scratch_inp.write_text(inp_content, encoding="utf-8")

        with scratch_out.open("w", encoding="utf-8") as handle:
            subprocess.run(
                [DEFAULT_ORCA_BIN, scratch_inp.name],
                cwd=str(scratch_dir),
                stdout=handle,
                stderr=subprocess.STDOUT,
                env=_build_env(),
                check=False,
            )

        shutil.copy2(scratch_out, out_path)
        if scratch_xyz.exists():
            shutil.copy2(scratch_xyz, xyz_out)
    elapsed = time.monotonic() - t0

    energy, ok = parse_orca_output(out_path)
    if energy is None or not ok:
        raise RuntimeError(f"ORCA job failed: {out_path} (terminated={ok}, energy={energy})")

    return OrcaResult(
        energy_hartree=energy,
        converged=ok,
        runtime_seconds=elapsed,
        xyz_path=xyz_out if xyz_out.exists() else None,
        out_path=out_path,
    )


def h_only_opt_block() -> str:
    """ORCA %geom block that optimizes only hydrogen coordinates (heavy atoms frozen)."""
    return "%geom\n  OptimizeHydrogens true\nend\n"


def dihedral_constraint_block(atom_indices_0based: Sequence[int], angle_deg: float) -> str:
    """ORCA %geom block constraining a single dihedral (0-based indices) to angle_deg."""
    i, j, k, l = atom_indices_0based
    return (
        "%geom\n"
        "  Constraints\n"
        f"    {{ D {i} {j} {k} {l} {angle_deg:.2f} C }}\n"
        "  end\n"
        "end\n"
    )
