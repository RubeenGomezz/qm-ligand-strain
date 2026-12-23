# `qm-ligand-strain` — QM/Semiempirical Ligand Conformational Strain & Torsion Profiler

> 🇪🇸 **[Leer este README en español](README.es.md)**

A reproducible **CADD / medicinal chemistry** Python package and CLI (`qm-strain`) for quantifying **bioactive ligand conformational strain ($\Delta E_{\text{strain}}$)** and **relaxed 1D torsion potential energy surfaces (PES)** in water across four levels of theory:

**RDKit `MMFF94s`** → **ORCA 7 `GFN2-xTB` (`ALPB Water`)** → **ORCA 7 `r2SCAN-3c` (`CPCM Water`)** → **ORCA 7 `ωB97X-D4/def2-TZVP` (`CPCM Water`)** *(with optional Microsoft **Skala 1.1** support)*.

---

## Why This Matters in Drug Discovery (CADD)

- **Torsion accuracy:** Classical force fields (`MMFF94s`) frequently mispredict rotational barriers of conjugated and heteroatom-rich pharmacophores (sulfonamides, amides, biaryls), leading to distorted docking poses and poor FEP/SAR predictions.
- **Bioactive conformational strain ($\Delta E_{\text{strain}}$):** Even a ligand with strong protein–ligand interactions can lose 10–100× potency if its bound conformation carries `>3–5 kcal/mol` of internal strain relative to its global minimum in aqueous solution.

---

## 1. Relaxed 1D Torsion PES Benchmark (Water)

Relaxed constrained dihedral scans (`0°–90°`, `15°` steps; mirrored to `180°` by $C_2$ phenyl symmetry) on three classic medicinal chemistry fragments, benchmarked against **`ωB97X-D4/def2-TZVP CPCM(Water)`**:

| Fragment (Dihedral) | Barrier `ωB97X-D4` | Barrier `r2SCAN-3c` | Barrier `GFN2-xTB` | Barrier `MMFF94s` | MAE `r2SCAN-3c` | MAE `GFN2-xTB` | MAE `MMFF94s` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Benzamide** (`O=C–C_ar–C_ar`) | `2.65` | `2.98` | `1.82` | `3.53` | **`0.142`** | `0.351` | **`1.088`** |
| **2-Phenylpyridine** (`N–C_ar–C_ar–C_ar`) | `2.77` | `3.65` | `2.44` | `3.12` | `0.318` | **`0.162`** | `0.334` |
| **Benzenesulfonamide** (`N–S–C_ar–C_ar`) | `2.67` | `3.08` | `1.40` | **`5.06`** | **`0.154`** | `0.571` | **`2.522`** |

*(All energies in kcal/mol.)*

![Relaxed 1D Torsion PES Benchmark](figures/torsion_pes_benchmark.png)

**Key takeaway:** On **benzenesulfonamide** (the core pharmacophore of Celecoxib and carbonic anhydrase inhibitors), `MMFF94s` nearly doubles the rotational barrier (`5.06` vs `2.67 kcal/mol`, MAE `2.52 kcal/mol`), whereas **`r2SCAN-3c CPCM(Water)`** reproduces `ωB97X-D4/def2-TZVP` within **`0.15 kcal/mol` MAE** (16× more accurate).

---

## 2. Bioactive Conformational Strain on Real PDB Crystal Poses

Matched-state conformational strain ($\Delta E_{\text{strain}} = E_{\text{bioactive, H-opt}} - E_{\text{global min in water}}$) computed on three FDA-approved COX inhibitors extracted directly from **RCSB PDB** at physiological protonation (**pH 7.4**):

| Drug (PDB / Target) | Charge (pH 7.4) | `MMFF94s` | `GFN2-xTB` (ALPB) | `r2SCAN-3c` (CPCM) | **`ωB97X-D4/TZVP` (CPCM)** |
|---|---:|---:|---:|---:|---:|
| **Ibuprofen** (`1EQG`, COX-1) | `-1` | `18.25` | `8.95` | `7.03` | **`7.21`** |
| **Naproxen** (`3NT1`, COX-2) | `-1` | `4.85` | `4.71` | `4.92` | **`5.06`** |
| **Celecoxib** (`3LN1`, COX-2) | `0` | `19.62` | `10.06` | `13.80` | **`10.76`** |

*(All $\Delta E_{\text{strain}}$ values in kcal/mol; heavy atoms frozen at X-ray coordinates with hydrogens relaxed at each level of theory.)*

![PDB Bioactive Conformational Strain](figures/pdb_bioactive_strain.png)

**Key takeaway:**
- On unrelaxed X-ray heavy-atom poses, **`MMFF94s` inflates apparent strain by +9 to +11 kcal/mol** on Ibuprofen (`18.25` vs `7.21`) and Celecoxib (`19.62` vs `10.76`) due to crystallographic bond-length/angle noise and poor sulfonamide/carboxylate force-field stiffness—a classic CADD pitfall (Perola & Charifson 2004; Peach et al. 2017).
- **`GFN2-xTB ALPB(Water)`** eliminates the vast majority of that artifact in ~1 s/conformer (within `0.3–1.7 kcal/mol` of `ωB97X-D4/def2-TZVP`), making `ETKDGv3 → GFN2-xTB → r2SCAN-3c / ωB97X-D4` an ideal tiered workflow.

---

## Installation & CLI Usage

```bash
pip install -e .
pytest -v
```

### Run Bioactive Strain on a 3D Ligand Pose (`.sdf`)
```bash
qm-strain strain \
  --sdf data/pdb_ligands/ibuprofen_1eqg_ph74.sdf \
  --name ibuprofen_1eqg \
  --nprocs 4 \
  --high-level wb97xd4   # options: wb97xd4 | skala | none
```

### Run a 1D Relaxed Torsion PES Scan from `SMILES`
```bash
qm-strain torsion \
  --smiles "NS(=O)(=O)c1ccccc1" \
  --name benzenesulfonamide \
  --dihedral 0,1,4,5 \
  --step 15 \
  --nprocs 4 \
  --high-level wb97xd4
```

### Reproduce All Benchmarks & Figures
```bash
python benchmarks/run_torsion_benchmark.py
python benchmarks/run_pdb_strain_study.py
python benchmarks/plot_all.py
```

---

## Repository Structure

```text
qm-ligand-strain/
├── src/qm_ligand_strain/
│   ├── conformers.py    # RDKit ETKDGv3 conformer generation, MMFF94s, symmetry-aware RMSD pruning
│   ├── orca_runner.py   # ORCA 7.0.0 wrapper with fast /tmp scratch staging & H-only/dihedral constraints
│   ├── strain.py        # Tiered bioactive strain pipeline, Boltzmann populations (298.15 K), risk flags
│   ├── torsion.py       # 1D relaxed PES torsion scanner across MMFF94s, xTB, r2SCAN-3c, wB97X-D4/Skala
│   ├── plotting.py      # Publication-grade Matplotlib visualizations
│   └── cli.py           # `qm-strain` CLI entrypoint
├── benchmarks/          # Reproducible torsion & PDB crystal-pose benchmark runners
├── data/pdb_ligands/    # Curated pH 7.4 crystal poses (1EQG, 3NT1, 3LN1)
├── results/             # Machine-readable CSV outputs
├── figures/             # Generated PNG plots
└── tests/               # Unit tests (pytest)
```

## Technical Notes

- **HPC/WSL I/O hygiene:** `orca_runner.py` automatically stages ORCA scratch in native Linux `/tmp` and copies only `.out` and `.xyz` back to the target directory, avoiding 10–20× slowdowns on WSL `/mnt/*` or network filesystems.
- **ORCA 7.0.0 + Skala 1.1:** Supported via `--high-level skala` (with `NThreads_Skala 8` and automatic `LD_LIBRARY_PATH` wiring for LibTorch `2.12.1+cpu`).

## References

- Perola, E.; Charifson, P. S. *J. Med. Chem.* **2004**, 47, 2499–2510 (Conformational analysis of drug-like molecules bound to proteins).
- Peach, M. L. et al. *J. Chem. Inf. Model.* **2017**, 57, 1345–1356 (Quantum-mechanical ligand strain energies).
- Grimme, S. et al. *J. Chem. Phys.* **2021**, 154, 064103 (`r2SCAN-3c`).
- Bannwarth, C. et al. *J. Chem. Theory Comput.* **2019**, 15, 1652–1671 (`GFN2-xTB`).
