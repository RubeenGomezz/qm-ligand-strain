"""Publication-grade figures for torsion PES scans and PDB bioactive ligand strain."""

from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def _apply_style() -> None:
    plt.rcParams.update({
        "font.size": 10.5,
        "axes.titlesize": 11.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 10.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 200,
    })


def plot_torsion_benchmark(profiles_csv: Path, summary_csv: Path, out_png: Path) -> None:
    """Plot 3-panel relaxed torsion PES profiles (0-180 deg via C2 phenyl symmetry) across methods."""
    _apply_style()
    with profiles_csv.open(newline="", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    with summary_csv.open(newline="", encoding="utf-8-sig") as f:
        sum_map = {r["fragment"]: r for r in csv.DictReader(f)}

    by_frag = defaultdict(list)
    for r in rows:
        by_frag[r["fragment"]].append(r)

    frags = list(by_frag.keys())
    fig, axes = plt.subplots(1, len(frags), figsize=(14.0, 4.6), sharey=False)
    if len(frags) == 1:
        axes = [axes]

    styles = [
        ("wb97xd4_cpcm_kcal", "ωB97X-D4/def2-TZVP (CPCM)", "#111111", "-o", 2.2),
        ("r2scan3c_cpcm_kcal", "r2SCAN-3c (CPCM)", "#1f77b4", "--s", 1.9),
        ("xtb2_alpb_kcal", "GFN2-xTB (ALPB)", "#2ca02c", "-.^", 1.7),
        ("mmff94s_kcal", "MMFF94s (RDKit)", "#d62728", ":d", 1.8),
    ]

    for ax, frag in zip(axes, frags):
        frows = sorted(by_frag[frag], key=lambda r: float(r["angle_deg"]))
        ang_half = [float(r["angle_deg"]) for r in frows]
        # Mirror 0..90 -> 0..180 by C2 phenyl ring symmetry for intuitive full-period view
        ang_full = ang_half + [180.0 - a for a in reversed(ang_half[:-1])]

        for col, label, color, fmt, lw in styles:
            vals_half = [float(r[col]) for r in frows]
            vals_full = vals_half + list(reversed(vals_half[:-1]))
            ax.plot(ang_full, vals_full, fmt, label=label, color=color, linewidth=lw, markersize=4.5, alpha=0.9)

        s = sum_map[frag]
        ax.set_title(s["label"])
        ax.set_xlabel("Dihedral Angle (°)")
        ax.set_xticks([0, 30, 60, 90, 120, 150, 180])
        ax.grid(linestyle=":", alpha=0.5)
        ax.text(
            0.04,
            0.95,
            f"MAE vs ωB97X-D4:\n"
            f"r2SCAN-3c: {float(s['mae_r2scan3c_vs_wb97xd4_kcal']):.2f}\n"
            f"GFN2-xTB:  {float(s['mae_xtb2_vs_wb97xd4_kcal']):.2f}\n"
            f"MMFF94s:   {float(s['mae_mmff_vs_wb97xd4_kcal']):.2f} kcal/mol",
            transform=ax.transAxes,
            va="top",
            ha="left",
            fontsize=8.2,
            family="monospace",
            bbox={"boxstyle": "round,pad=0.35", "facecolor": "white", "alpha": 0.88, "edgecolor": "#cccccc"},
        )

    axes[0].set_ylabel("Relative Energy (kcal/mol)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=4, frameon=False, bbox_to_anchor=(0.5, 0.99), fontsize=9.5)
    fig.suptitle("Relaxed 1D Torsion PES in Water: Force Field vs. Semiempirical vs. QM (ORCA 7)", y=1.04, fontsize=12.5, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.92])
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    plt.close(fig)


def plot_pdb_strain(summary_csv: Path, out_png: Path) -> None:
    """Plot grouped bar chart of bioactive conformational strain across 4 levels of theory."""
    _apply_style()
    with summary_csv.open(newline="", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))

    labels = [f"{r['drug']}\n({r['pdb_id']} / {r['target']}, q={r['charge']})" for r in rows]
    methods = [
        ("mmff_strain_kcal", "MMFF94s (RDKit)", "#d62728"),
        ("xtb_strain_kcal", "GFN2-xTB (ALPB)", "#2ca02c"),
        ("dft_strain_kcal", "r2SCAN-3c (CPCM)", "#1f77b4"),
        ("ref_strain_kcal", "ωB97X-D4/TZVP (CPCM)", "#111111"),
    ]

    x = np.arange(len(rows))
    width = 0.19
    fig, ax = plt.subplots(figsize=(10.5, 5.2))

    for i, (col, label, color) in enumerate(methods):
        vals = [float(r[col]) for r in rows]
        bars = ax.bar(x + (i - 1.5) * width, vals, width, label=label, color=color, alpha=0.88)
        for bar, v in zip(bars, vals):
            ax.text(
                bar.get_x() + bar.get_width() / 2.0,
                v + 0.35,
                f"{v:.1f}",
                ha="center",
                va="bottom",
                fontsize=8.5,
                fontweight="bold",
            )

    ax.axhline(3.0, color="#2ca02c", linestyle="--", linewidth=1.1, alpha=0.8, label="Low/Mod threshold (3 kcal/mol)")
    ax.axhline(5.0, color="#d62728", linestyle="--", linewidth=1.1, alpha=0.8, label="High strain alert (5 kcal/mol)")

    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("Bioactive Conformational Strain, ΔE_strain (kcal/mol)")
    ax.set_title("Crystal Pose Conformational Strain in Water (pH 7.4 Matched Protonation)")
    ax.set_ylim(0, max(float(r[m[0]]) for r in rows for m in methods) * 1.18)
    ax.legend(frameon=False, loc="upper right", fontsize=9.5)
    ax.grid(axis="y", linestyle=":", alpha=0.5)

    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    plt.close(fig)
