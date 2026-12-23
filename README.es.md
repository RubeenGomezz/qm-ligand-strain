# `qm-ligand-strain` — Perfilador QM/Semiempírico de Tensión Conformacional y Torsiones de Ligandos

> 🇬🇧 **[Read this README in English](README.md)**

Paquete Python y CLI (`qm-strain`) reproducible para **CADD / química médica**, diseñado para cuantificar la **tensión conformacional bioactiva ($\Delta E_{\text{strain}}$)** y **perfiles de torsión relajados (PES 1D)** en agua a cuatro niveles de teoría:

**RDKit `MMFF94s`** → **ORCA 7 `GFN2-xTB` (`ALPB Water`)** → **ORCA 7 `r2SCAN-3c` (`CPCM Water`)** → **ORCA 7 `ωB97X-D4/def2-TZVP` (`CPCM Water`)** *(con soporte opcional para **Skala 1.1**)*.

---

## 1. Benchmark de Torsiones Relajadas en Agua (PES 1D)

Escaneos relajados (`0°–90°` cada `15°`, reflejados a `180°` por simetría $C_2$ del anillo fenilo) sobre tres fragmentos clásicos de química médica frente a **`ωB97X-D4/def2-TZVP CPCM(Water)`**:

| Fragmento (Diedro) | Barrera `ωB97X-D4` | Barrera `r2SCAN-3c` | Barrera `GFN2-xTB` | Barrera `MMFF94s` | MAE `r2SCAN-3c` | MAE `GFN2-xTB` | MAE `MMFF94s` |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Benzamida** (`O=C–C_ar–C_ar`) | `2.65` | `2.98` | `1.82` | `3.53` | **`0.142`** | `0.351` | **`1.088`** |
| **2-Fenilpiridina** (`N–C_ar–C_ar–C_ar`) | `2.77` | `3.65` | `2.44` | `3.12` | `0.318` | **`0.162`** | `0.334` |
| **Bencenosulfonamida** (`N–S–C_ar–C_ar`) | `2.67` | `3.08` | `1.40` | **`5.06`** | **`0.154`** | `0.571` | **`2.522`** |

*(Energías en kcal/mol.)*

![Benchmark de torsiones PES 1D](figures/torsion_pes_benchmark.png)

- En **bencenosulfonamida** (el farmacóforo central de Celecoxib), `MMFF94s` casi duplica la barrera rotacional (`5.06` vs `2.67 kcal/mol`, MAE `2.52 kcal/mol`), mientras **`r2SCAN-3c CPCM(Water)`** reproduce `ωB97X-D4/def2-TZVP` con **`0.15 kcal/mol` de MAE** (16× más preciso).

---

## 2. Tensión Conformacional Bioactiva en Poses Cristalográficas del PDB

Cálculo de $\Delta E_{\text{strain}} = E_{\text{pose bioactiva (H-opt)}} - E_{\text{mínimo global en agua}}$ sobre tres fármacos reales inhibidores de COX extraídos de **RCSB PDB** en su estado de protonación fisiológico (**pH 7.4**):

| Fármaco (PDB / Diana) | Carga (pH 7.4) | `MMFF94s` | `GFN2-xTB` (ALPB) | `r2SCAN-3c` (CPCM) | **`ωB97X-D4/TZVP` (CPCM)** |
|---|---:|---:|---:|---:|---:|
| **Ibuprofeno** (`1EQG`, COX-1) | `-1` | `18.25` | `8.95` | `7.03` | **`7.21`** |
| **Naproxeno** (`3NT1`, COX-2) | `-1` | `4.85` | `4.71` | `4.92` | **`5.06`** |
| **Celecoxib** (`3LN1`, COX-2) | `0` | `19.62` | `10.06` | `13.80` | **`10.76`** |

*(Valores de $\Delta E_{\text{strain}}$ en kcal/mol; átomos pesados fijos en coordenadas cristalográficas y solo hidrógenos relajados a cada nivel de teoría.)*

![Tensión conformacional bioactiva PDB](figures/pdb_bioactive_strain.png)

- Sobre poses cristalográficas sin relajar átomos pesados, **`MMFF94s` infla artificialmente la tensión entre +9 y +11 kcal/mol** en Ibuprofeno (`18.25` vs `7.21`) y Celecoxib (`19.62` vs `10.76`).
- **`GFN2-xTB ALPB(Water)`** corrige casi por completo ese artefacto en ~1 s/confórmero (`0.3–1.7 kcal/mol` frente a `ωB97X-D4/def2-TZVP`), validando el flujo escalonado `ETKDGv3 → GFN2-xTB → r2SCAN-3c / ωB97X-D4`.

---

## Uso rápido del CLI

```bash
pip install -e .
pytest -v

# Tensión bioactiva sobre un SDF
qm-strain strain --sdf data/pdb_ligands/ibuprofen_1eqg_ph74.sdf --name ibuprofen_1eqg --nprocs 4

# Escaneo de torsión relajado desde SMILES
qm-strain torsion --smiles "NS(=O)(=O)c1ccccc1" --name benzenesulfonamide --dihedral 0,1,4,5 --step 15
```
