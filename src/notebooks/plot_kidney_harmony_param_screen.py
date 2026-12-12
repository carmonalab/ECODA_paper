#!/usr/bin/env python3
"""Render internal diagnostic UMAP and metrics trade-off PDFs for the
Kidney_KPMP_full 7-config Harmony parameter screen.

Reads only compact local derived files in:
  data/derived/kidney_harmony_param_screen_20261207/
Writes unnumbered internal diagnostic PDFs in:
  plots/internal_diagnostics/
"""

from __future__ import annotations

import hashlib
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = REPO_ROOT / "data" / "derived" / "kidney_harmony_param_screen_20261207"
OUT_DIR = REPO_ROOT / "plots" / "internal_diagnostics"

CONFIG_ORDER = [
    "default",
    "theta4",
    "theta6",
    "theta8",
    "theta4_sigma0.2",
    "theta4_lamb0.5",
    "theta6_sigma0.2",
]

CONFIG_LABELS = {
    "default": "default\n(θ=2, σ=0.1, λ=auto, ε=1e-2)",
    "theta4": "theta4\n(θ=4, σ=0.1, λ=auto, ε=1e-4)",
    "theta6": "theta6\n(θ=6, σ=0.1, λ=auto, ε=1e-4)",
    "theta8": "theta8\n(θ=8, σ=0.1, λ=auto, ε=1e-4)",
    "theta4_sigma0.2": "theta4_sigma0.2\n(θ=4, σ=0.2, λ=auto, ε=1e-4)",
    "theta4_lamb0.5": "theta4_lamb0.5\n(θ=4, σ=0.1, λ=0.5, ε=1e-4)",
    "theta6_sigma0.2": "theta6_sigma0.2\n(θ=6, σ=0.2, λ=auto, ε=1e-4)",
}

COLUMNS = [
    ("suspension_type", "Batch: suspension_type"),
    ("subclass.l1", "Cell type: subclass.l1"),
    ("condition.l1", "Biology: condition.l1"),
]


def build_palette(column: str, levels: list[str]) -> dict[str, list[float]]:
    """Match run_singlecell_batch_geometry.py palette convention."""
    if len(levels) <= 10:
        cmap = plt.get_cmap("tab10").colors
        return {label: list(cmap[k]) for k, label in enumerate(levels)}
    return {
        label: mcolors.hsv_to_rgb(
            [
                int(hashlib.sha256((column + "\0" + label).encode()).hexdigest()[:8], 16)
                / 2**32,
                0.65,
                0.80,
            ]
        ).tolist()
        for label in levels
    }


def draw_order_for_ids(ids: list[str]) -> np.ndarray:
    """Hash-shuffled draw order matching Kidney_KPMP_full_UMAP.pdf."""
    order = sorted(
        range(len(ids)),
        key=lambda i: (
            hashlib.sha256(("draw-seed0\0" + ids[i]).encode()).digest(),
            ids[i],
        ),
    )
    return np.asarray(order, dtype=np.int64)


def plot_umap_grid(metrics_df: pd.DataFrame, frames: dict[str, pd.DataFrame]) -> Path:
    ref_ids = frames[CONFIG_ORDER[0]]["cell_id"].astype(str).tolist()
    order = draw_order_for_ids(ref_ids)

    palettes = {}
    for col, _ in COLUMNS:
        levels = sorted(
            {
                str(x)
                for df in frames.values()
                for x in df[col].dropna().unique()
                if str(x).strip()
            }
        )
        palettes[col] = build_palette(col, levels)

    metrics_by_cfg = metrics_df.set_index("config").to_dict(orient="index")

    nrows = len(CONFIG_ORDER)
    ncols = len(COLUMNS)
    fig, axes = plt.subplots(
        nrows,
        ncols,
        figsize=(16.5, 3.15 * nrows + 2.4),
        squeeze=False,
    )

    for r, cfg in enumerate(CONFIG_ORDER):
        df = frames[cfg]
        m = metrics_by_cfg[cfg]
        u1 = df["UMAP1"].to_numpy()[order]
        u2 = df["UMAP2"].to_numpy()[order]

        row_label = (
            f"{CONFIG_LABELS[cfg]}\n"
            f"iLISI={m['iLISI_norm']:.4f} | "
            f"cLISI_l1={m['cLISI_l1_norm']:.4f} | "
            f"cLISI_l3={m['cLISI_l3_norm']:.4f}\n"
            f"bio ANOSIM={m['bio_ANOSIM']:.3f} | "
            f"batch ANOSIM={m['batch_ANOSIM']:.3f}"
        )

        for c, (col, col_title) in enumerate(COLUMNS):
            ax = axes[r, c]
            pal = palettes[col]
            vals = df[col].astype(str).to_numpy()
            colors = np.asarray(
                [pal.get(v, [0.74, 0.74, 0.74]) for v in vals], dtype=np.float32
            )[order]
            ax.scatter(u1, u2, c=colors, s=0.35, alpha=0.85, linewidths=0, rasterized=True)
            ax.set_xticks([])
            ax.set_yticks([])
            for spine in ("top", "right"):
                ax.spines[spine].set_visible(False)
            if r == 0:
                ax.set_title(col_title, fontsize=11.5, fontweight="bold", pad=10)
            if c == 0:
                ax.set_ylabel(
                    row_label,
                    fontsize=8.2,
                    rotation=0,
                    ha="right",
                    va="center",
                    labelpad=12,
                )

    # Shared column legends placed cleanly below the bottom row
    for c, (col, col_title) in enumerate(COLUMNS):
        ax = axes[nrows - 1, c]
        pal = palettes[col]
        handles = [
            Line2D(
                [],
                [],
                linestyle="",
                marker="o",
                color=color,
                markersize=4.5,
                label=label,
            )
            for label, color in pal.items()
        ]
        ncol_leg = 2 if len(handles) <= 4 else 3
        ax.legend(
            handles=handles,
            title=col_title,
            title_fontsize=8.5,
            fontsize=7.2,
            ncol=ncol_leg,
            loc="upper center",
            bbox_to_anchor=(0.5, -0.06),
            frameon=False,
            columnspacing=0.9,
            handletextpad=0.3,
        )

    fig.suptitle(
        "Kidney_KPMP_full (post-GTF, 283,290 cells, 80 samples) — 7-Config Harmony Parameter Screen\n"
        "Display: 100,000 batch-balanced cells per row (hash-shuffled draw order); "
        "metrics: full-population 50D ANN90 LISI & ECODA_Leiden (res=2.0, CLR+0.5) ANOSIM",
        fontsize=12.5,
        fontweight="bold",
        y=0.988,
    )
    fig.subplots_adjust(left=0.22, right=0.985, top=0.935, bottom=0.095, hspace=0.14, wspace=0.08)

    out_path = OUT_DIR / "Kidney_KPMP_full_harmony_param_screen_UMAP.pdf"
    fig.savefig(out_path, dpi=200)
    plt.close(fig)
    return out_path


def _place_labels(ax, xs, ys, labels, colors):
    """Deterministic greedy offset placement to avoid overlapping text labels."""
    x_span = max(float(np.ptp(xs)), 1e-6)
    y_span = max(float(np.ptp(ys)), 1e-6)
    candidates = [
        (8, 8, "left", "bottom"),
        (8, -10, "left", "top"),
        (-8, 8, "right", "bottom"),
        (-8, -10, "right", "top"),
        (0, 11, "center", "bottom"),
        (0, -12, "center", "top"),
        (12, 0, "left", "center"),
        (-12, 0, "right", "center"),
    ]
    placed = []
    # Sort by x so labels spread predictably
    idxs = np.argsort(xs)
    for i in idxs:
        x_norm = (xs[i] - np.min(xs)) / x_span
        y_norm = (ys[i] - np.min(ys)) / y_span
        best_cand = candidates[0]
        best_score = -1e9
        for dx, dy, ha, va in candidates:
            px = x_norm + dx * 0.012
            py = y_norm + dy * 0.012
            # Penalize going outside [0.02, 0.98]
            edge_pen = 0.0
            if px < 0.04 or px > 0.96:
                edge_pen -= 1.0
            if py < 0.04 or py > 0.96:
                edge_pen -= 1.0
            min_dist = min(
                (np.hypot((px - ox) * 0.85, (py - oy) * 1.4) for ox, oy in placed),
                default=1.0,
            )
            score = min_dist + edge_pen
            if score > best_score:
                best_score = score
                best_cand = (dx, dy, ha, va)
        dx, dy, ha, va = best_cand
        placed.append((x_norm + dx * 0.012, y_norm + dy * 0.012))
        ax.annotate(
            labels[i],
            (xs[i], ys[i]),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=8.5,
            fontweight="bold" if labels[i] == "default" else "normal",
            color=colors[i],
            ha=ha,
            va=va,
            arrowprops=dict(arrowstyle="-", color=colors[i], lw=0.7, alpha=0.6),
        )


def plot_metrics_tradeoff(metrics_df: pd.DataFrame) -> Path:
    df = metrics_df.set_index("config").loc[CONFIG_ORDER].reset_index()
    cmap = plt.get_cmap("tab10")
    cfg_colors = {cfg: cmap(i) for i, cfg in enumerate(CONFIG_ORDER)}
    colors = [cfg_colors[c] for c in df["config"]]
    markers = ["s" if c == "default" else "o" for c in df["config"]]

    fig, axes = plt.subplots(1, 3, figsize=(17.0, 5.6))

    panels = [
        (
            axes[0],
            "iLISI_norm",
            "cLISI_l1_norm",
            "50D Batch Mixing (iLISI_norm, higher = better)",
            "50D Broad Cell-Type Preservation (cLISI_l1_norm, higher = better)",
            "A. 50D LISI Trade-off: Batch vs. subclass.l1",
        ),
        (
            axes[1],
            "iLISI_norm",
            "cLISI_l3_norm",
            "50D Batch Mixing (iLISI_norm, higher = better)",
            "50D Fine Cell-Type Preservation (cLISI_l3_norm, higher = better)",
            "B. 50D LISI Trade-off: Batch vs. subclass.l3",
        ),
        (
            axes[2],
            "batch_ANOSIM",
            "bio_ANOSIM",
            "ECODA_Leiden Batch ANOSIM (suspension_type, lower = better)",
            "ECODA_Leiden Bio ANOSIM (condition.l1, higher = better)",
            "C. Downstream ECODA_Leiden (res=2.0, CLR+0.5)",
        ),
    ]

    # Explicit non-overlapping label offsets (dx, dy, ha, va) per panel
    offsets_by_panel = {
        "cLISI_l1_norm": {
            "default": (10, 12, "left", "bottom"),
            "theta4_sigma0.2": (-8, 22, "right", "bottom"),
            "theta6_sigma0.2": (-10, -22, "right", "top"),
            "theta4": (-6, -24, "right", "top"),
            "theta6": (0, 24, "center", "bottom"),
            "theta8": (14, -22, "left", "top"),
            "theta4_lamb0.5": (0, 18, "center", "bottom"),
        },
        "cLISI_l3_norm": {
            "default": (10, 12, "left", "bottom"),
            "theta4_sigma0.2": (-8, 20, "right", "bottom"),
            "theta6_sigma0.2": (-8, -22, "right", "top"),
            "theta4": (-12, 20, "right", "bottom"),
            "theta6": (0, -26, "center", "top"),
            "theta8": (10, -14, "left", "top"),
            "theta4_lamb0.5": (0, 20, "center", "bottom"),
        },
        "bio_ANOSIM": {
            "default": (-10, -14, "right", "top"),
            "theta4_sigma0.2": (10, 12, "left", "bottom"),
            "theta6_sigma0.2": (-10, -14, "right", "top"),
            "theta4": (0, 14, "center", "bottom"),
            "theta6": (0, -16, "center", "top"),
            "theta8": (12, -4, "left", "center"),
            "theta4_lamb0.5": (12, -8, "left", "top"),
        },
    }

    for ax, xcol, ycol, xlabel, ylabel, title in panels:
        xs = df[xcol].to_numpy(dtype=float)
        ys = df[ycol].to_numpy(dtype=float)
        for i, cfg in enumerate(df["config"]):
            ax.scatter(
                xs[i],
                ys[i],
                c=[colors[i]],
                marker=markers[i],
                s=95 if cfg == "default" else 75,
                edgecolors="black",
                linewidths=0.8,
                zorder=4,
            )
            dx, dy, ha, va = offsets_by_panel[ycol][cfg]
            ax.annotate(
                cfg,
                (xs[i], ys[i]),
                xytext=(dx, dy),
                textcoords="offset points",
                fontsize=8.3,
                fontweight="bold" if cfg in ("default", "theta4_lamb0.5") else "normal",
                color=colors[i],
                ha=ha,
                va=va,
                arrowprops=dict(arrowstyle="-", color=colors[i], lw=0.8, alpha=0.65),
            )
        # Expand limits slightly for clean label room
        x_pad = max(float(np.ptp(xs)) * 0.24, 0.01)
        y_pad = max(float(np.ptp(ys)) * 0.35, 0.0005)
        ax.set_xlim(xs.min() - x_pad, xs.max() + x_pad)
        ax.set_ylim(ys.min() - y_pad, ys.max() + y_pad)
        ax.set_xlabel(xlabel, fontsize=9.5)
        ax.set_ylabel(ylabel, fontsize=9.5)
        ax.set_title(title, fontsize=10.5, fontweight="bold", pad=10)
        ax.grid(True, linestyle="--", alpha=0.35)
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)

    # Highlight ideal corners subtly
    axes[0].text(0.97, 0.96, "Ideal ↗", transform=axes[0].transAxes, ha="right", va="top", fontsize=8, color="#2b6cb0", style="italic")
    axes[1].text(0.97, 0.96, "Ideal ↗", transform=axes[1].transAxes, ha="right", va="top", fontsize=8, color="#2b6cb0", style="italic")
    axes[2].text(0.03, 0.96, "↖ Ideal", transform=axes[2].transAxes, ha="left", va="top", fontsize=8, color="#2b6cb0", style="italic")

    fig.suptitle(
        "Kidney_KPMP_full (post-GTF, 283,290 cells, 80 samples) — Harmony Parameter Screen Metrics Trade-off\n"
        "Square = current Stage 3 default (θ=2, σ=0.1, λ=auto, ε=1e-2, max_iter=10); Circles = candidate configs (ε=1e-4, max_iter=15)",
        fontsize=11.5,
        fontweight="bold",
        y=0.98,
    )
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.91])

    out_path = OUT_DIR / "Kidney_KPMP_full_harmony_param_screen_metrics.pdf"
    fig.savefig(out_path, dpi=200)
    plt.close(fig)
    return out_path


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    metrics_path = DATA_DIR / "metrics_summary.csv"
    metrics_df = pd.read_csv(metrics_path)
    frames = {
        cfg: pd.read_feather(DATA_DIR / f"{cfg}_display.feather")
        for cfg in CONFIG_ORDER
    }
    umap_pdf = plot_umap_grid(metrics_df, frames)
    metrics_pdf = plot_metrics_tradeoff(metrics_df)
    print(f"Wrote {umap_pdf}")
    print(f"Wrote {metrics_pdf}")


if __name__ == "__main__":
    main()
