#!/usr/bin/env python3
"""Render internal diagnostic metrics trade-off and UMAP PDFs for the
Kidney_KPMP_full extended 18-config Harmony parameter screen.

Reads compact local derived files in:
  data/derived/kidney_harmony_param_screen_ext_20261208/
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
DATA_DIR = REPO_ROOT / "data" / "derived" / "kidney_harmony_param_screen_ext_20261208"
OUT_DIR = REPO_ROOT / "plots" / "internal_diagnostics"

UMAP_CONFIGS = [
    "default",
    "t2_l0.5",
    "t4_l0.5_s0.05",
    "t4_l0.5_nc50",
    "t4_l0.5",
    "t8_l0.2",
    "t4_l0.5_nc200",
    "t6_l0.2_nc200",
]

UMAP_LABELS = {
    "default": "default\n(θ=2, σ=0.1, λ=auto, nc=100, ε=1e-2)",
    "t2_l0.5": "t2_l0.5\n(θ=2, σ=0.1, λ=0.5, nc=100)",
    "t4_l0.5_s0.05": "t4_l0.5_s0.05\n(θ=4, σ=0.05, λ=0.5, nc=100)",
    "t4_l0.5_nc50": "t4_l0.5_nc50\n(θ=4, σ=0.1, λ=0.5, nc=50)",
    "t4_l0.5": "t4_l0.5 [current anchor]\n(θ=4, σ=0.1, λ=0.5, nc=100)",
    "t8_l0.2": "t8_l0.2 [lowest R²]\n(θ=8, σ=0.1, λ=0.2, nc=100)",
    "t4_l0.5_nc200": "t4_l0.5_nc200\n(θ=4, σ=0.1, λ=0.5, nc=200)",
    "t6_l0.2_nc200": "t6_l0.2_nc200 [highest iLISI]\n(θ=6, σ=0.1, λ=0.2, nc=200)",
}

COLUMNS = [
    ("suspension_type", "Batch: suspension_type"),
    ("subclass.l1", "Cell type: subclass.l1"),
    ("condition.l1", "Biology: condition.l1 (post-hoc)"),
]


def build_palette(column: str, levels: list[str]) -> dict[str, list[float]]:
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
    order = sorted(
        range(len(ids)),
        key=lambda i: (
            hashlib.sha256(("draw-seed0\0" + ids[i]).encode()).digest(),
            ids[i],
        ),
    )
    return np.asarray(order, dtype=np.int64)


def plot_metrics(df: pd.DataFrame) -> Path:
    fig, axes = plt.subplots(2, 2, figsize=(15.5, 11.8))
    fig.suptitle(
        "Kidney KPMP (N = 283,290 cells, 80 samples): Extended 18-Config Harmony Parameter Screen\n"
        "Integration quality judged strictly on bio-independent batch mixing & cell-type preservation (cLISI)",
        fontsize=13,
        fontweight="bold",
        y=0.985,
    )

    # --- Panel A: Bio-independent Pareto frontier (iLISI vs cLISI_l3, colored by batch_R2) ---
    ax = axes[0, 0]
    sc = ax.scatter(
        df["iLISI_norm"],
        df["cLISI_l3_norm"],
        c=df["batch_r2"],
        cmap="viridis_r",
        s=90,
        edgecolors="black",
        linewidths=0.7,
        zorder=3,
    )
    cbar = fig.colorbar(sc, ax=ax, pad=0.02, fraction=0.046)
    cbar.set_label("50D batch R² (lower = better)", fontsize=9)

    offsets = {
        "default": (6, -4),
        "t2_l1.0": (6, -10),
        "t2_l0.5": (6, 2),
        "t2_l0.2": (6, 9),
        "t4_l0.5": (-72, 8),
        "t6_l0.2": (-56, -12),
        "t8_l0.2": (-54, 4),
        "t8_l0.5": (6, 5),
        "t4_l0.5_s0.05": (6, -4),
        "t6_l0.2_s0.05": (6, -4),
        "t4_l0.5_nc50": (6, 4),
        "t4_l0.5_nc200": (-92, 6),
        "t6_l0.2_nc200": (-95, -14),
    }
    for _, row in df.iterrows():
        cfg = row["config"]
        if cfg not in offsets:
            continue
        dx, dy = offsets[cfg]
        fw = "bold" if cfg in ("t4_l0.5", "t6_l0.2_nc200", "t4_l0.5_nc200", "default") else "normal"
        ax.annotate(
            cfg,
            (row["iLISI_norm"], row["cLISI_l3_norm"]),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=8,
            fontweight=fw,
            arrowprops=dict(arrowstyle="-", color="grey", lw=0.5, alpha=0.6),
        )
    ax.set_xlabel("50D Batch Mixing iLISI (normalized, higher = better)", fontsize=10)
    ax.set_ylabel("50D Cell-Type Preservation cLISI_l3 (higher = better)", fontsize=10)
    ax.set_title("A. Bio-Independent Trade-Off: Batch iLISI vs Fine cLISI_l3", fontsize=11, fontweight="bold")
    ax.grid(True, linestyle="--", alpha=0.35)

    # --- Panel B: 2D (theta, lamb) heatmap of 50D iLISI (sigma=0.1, nclust=100) ---
    ax = axes[0, 1]
    thetas = [2.0, 4.0, 6.0, 8.0]
    lambs = ["1.0", "0.5", "0.2", "0.1"]
    grid_ilisi = np.full((len(thetas), len(lambs)), np.nan)
    grid_txt = [["" for _ in lambs] for _ in thetas]
    sub = df[(df["sigma"] == 0.10) & (df["nclust"] == 100) & (df["lamb"] != "auto")]
    for i, th in enumerate(thetas):
        for j, lb in enumerate(lambs):
            m = sub[(sub["theta"] == th) & (sub["lamb"] == lb)]
            if len(m) == 1:
                r = m.iloc[0]
                grid_ilisi[i, j] = r["iLISI_norm"]
                grid_txt[i][j] = (
                    f"iLISI {r['iLISI_norm']:.4f}\n"
                    f"R² {r['batch_r2']:.4f}\n"
                    f"cL3 {r['cLISI_l3_norm']:.4f}"
                )
    im = ax.imshow(grid_ilisi, cmap="YlGnBu", vmin=0.13, vmax=0.195, aspect="auto")
    fig.colorbar(im, ax=ax, pad=0.02, fraction=0.046, label="50D iLISI")
    ax.set_xticks(range(len(lambs)))
    ax.set_xticklabels([f"λ = {x}" for x in lambs], fontsize=9.5)
    ax.set_yticks(range(len(thetas)))
    ax.set_yticklabels([f"θ = {int(x)}" for x in thetas], fontsize=9.5)
    for i in range(len(thetas)):
        for j in range(len(lambs)):
            if np.isnan(grid_ilisi[i, j]):
                ax.text(j, i, "—", ha="center", va="center", color="grey", fontsize=10)
            else:
                txt_col = "white" if grid_ilisi[i, j] > 0.168 else "black"
                ax.text(j, i, grid_txt[i][j], ha="center", va="center", color=txt_col, fontsize=8.2, fontweight="bold")
    ax.set_title("B. (θ, λ) Sweep at σ=0.10, nclust=100 (λ fixed removes auto plateau)", fontsize=11, fontweight="bold")

    # --- Panel C: Effect of sigma & nclust on iLISI and batch_R2 ---
    ax = axes[1, 0]
    cmp_cfgs = [
        "default",
        "t4_l0.5_s0.05",
        "t4_l0.5_nc50",
        "t4_l0.5",
        "t4_l0.5_nc200",
        "t6_l0.2_s0.05",
        "t6_l0.2",
        "t6_l0.2_nc200",
        "t8_l0.2",
    ]
    cdf = df.set_index("config").loc[cmp_cfgs].reset_index()
    y_pos = np.arange(len(cdf))
    bar_cols = [
        "#999999" if c == "default"
        else "#d95f02" if "s0.05" in c or "nc50" in c
        else "#1b9e77" if "nc200" in c
        else "#386cb0"
        for c in cdf["config"]
    ]
    bars = ax.barh(y_pos, cdf["iLISI_norm"], color=bar_cols, edgecolor="black", linewidth=0.6, alpha=0.88)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(cdf["config"], fontsize=9.2)
    ax.invert_yaxis()
    ax.set_xlim(0, 0.245)
    ax.set_xlabel("50D Batch Mixing iLISI (normalized, higher = better)", fontsize=10)
    for bar, (_, row) in zip(bars, cdf.iterrows()):
        ax.text(
            bar.get_width() + 0.003,
            bar.get_y() + bar.get_height() / 2,
            f"{row['iLISI_norm']:.4f}  (R²={row['batch_r2']:.4f}, cL3={row['cLISI_l3_norm']:.4f})",
            va="center",
            fontsize=8.0,
        )
    ax.set_title("C. Effect of σ (0.05 vs 0.10) & nclust (50 / 100 / 200)", fontsize=11, fontweight="bold")
    ax.grid(True, axis="x", linestyle="--", alpha=0.35)

    # --- Panel D: Post-hoc ECODA_Leiden Batch ANOSIM vs Bio ANOSIM ---
    ax = axes[1, 1]
    sc2 = ax.scatter(
        df["batch_ANOSIM"],
        df["bio_ANOSIM"],
        c=df["iLISI_norm"],
        cmap="plasma",
        s=90,
        edgecolors="black",
        linewidths=0.7,
        zorder=3,
    )
    fig.colorbar(sc2, ax=ax, pad=0.02, fraction=0.046, label="50D iLISI")
    d_offsets = {
        "default": (10, 6),
        "t2_l0.5": (-45, -14),
        "t4_l0.5_s0.05": (-75, -12),
        "t4_l0.5_nc50": (-55, -14),
        "t4_l0.5": (-62, -2),
        "t4_l0.5_nc200": (-84, -14),
        "t6_l0.2_nc200": (-86, 6),
        "t6_l0.2": (-56, 12),
        "t8_l0.2": (-56, -12),
        "t4_l1.0": (-52, -12),
        "t4_l0.1": (-48, -12),
    }
    for _, row in df.iterrows():
        cfg = row["config"]
        if cfg not in d_offsets:
            continue
        dx, dy = d_offsets[cfg]
        fw = "bold" if cfg in ("t4_l0.5", "t6_l0.2_nc200", "t4_l0.5_nc200", "default") else "normal"
        ax.annotate(
            cfg,
            (row["batch_ANOSIM"], row["bio_ANOSIM"]),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=8,
            fontweight=fw,
            arrowprops=dict(arrowstyle="-", color="grey", lw=0.5, alpha=0.6),
        )
    ax.set_xlabel("ECODA_Leiden Batch ANOSIM (suspension_type; lower = better)", fontsize=10)
    ax.set_ylabel("ECODA_Leiden Bio ANOSIM (condition.l1; post-hoc readout)", fontsize=10)
    ax.set_title("D. Post-Hoc ECODA_Leiden ANOSIM (NOT used to rank integration)", fontsize=11, fontweight="bold")
    ax.set_xlim(1.03, 0.28)
    ax.grid(True, linestyle="--", alpha=0.35)

    fig.tight_layout(rect=[0, 0, 1, 0.94])
    out_pdf = OUT_DIR / "Kidney_KPMP_full_harmony_ext_screen_metrics.pdf"
    fig.savefig(out_pdf, dpi=180)
    plt.close(fig)
    return out_pdf


def plot_umap_grid(df: pd.DataFrame, frames: dict[str, pd.DataFrame]) -> Path:
    ref_ids = frames[UMAP_CONFIGS[0]]["cell_id"].astype(str).tolist()
    order = draw_order_for_ids(ref_ids)

    palettes = {}
    for col, _ in COLUMNS:
        levels = sorted(
            {
                str(x)
                for f in frames.values()
                for x in f[col].dropna().unique()
                if str(x).strip()
            }
        )
        palettes[col] = build_palette(col, levels)

    metrics_by_cfg = df.set_index("config").to_dict(orient="index")
    nrows = len(UMAP_CONFIGS)
    ncols = len(COLUMNS)
    fig, axes = plt.subplots(nrows, ncols, figsize=(16.8, 3.05 * nrows + 2.4), squeeze=False)

    for r, cfg in enumerate(UMAP_CONFIGS):
        f = frames[cfg]
        m = metrics_by_cfg[cfg]
        u1 = f["UMAP1"].to_numpy()[order]
        u2 = f["UMAP2"].to_numpy()[order]

        row_label = (
            f"{UMAP_LABELS[cfg]}\n"
            f"iLISI={m['iLISI_norm']:.4f} | R²={m['batch_r2']:.4f} | "
            f"cLISI_l3={m['cLISI_l3_norm']:.4f}\n"
            f"post-hoc bio={m['bio_ANOSIM']:.3f} | batch={m['batch_ANOSIM']:.3f}"
        )

        for c, (col, col_title) in enumerate(COLUMNS):
            ax = axes[r, c]
            pal = palettes[col]
            vals = f[col].astype(str).to_numpy()
            colors = np.asarray([pal.get(v, [0.74, 0.74, 0.74]) for v in vals], dtype=np.float32)[order]
            ax.scatter(u1, u2, c=colors, s=0.35, alpha=0.85, linewidths=0, rasterized=True)
            ax.set_xticks([])
            ax.set_yticks([])
            for spine in ("top", "right"):
                ax.spines[spine].set_visible(False)
            if r == 0:
                ax.set_title(col_title, fontsize=11.5, fontweight="bold", pad=10)
            if c == 0:
                ax.set_ylabel(row_label, fontsize=8.0, rotation=0, ha="right", va="center", labelpad=12)

    for c, (col, _) in enumerate(COLUMNS):
        ax = axes[nrows - 1, c]
        pal = palettes[col]
        handles = [
            Line2D([], [], linestyle="", marker="o", markersize=5.2, markerfacecolor=pal[lv], markeredgecolor="none", label=lv)
            for lv in sorted(pal)
        ]
        ncol_leg = 2 if len(handles) <= 4 else 3
        ax.legend(
            handles=handles,
            loc="upper center",
            bbox_to_anchor=(0.5, -0.06),
            ncol=ncol_leg,
            frameon=False,
            fontsize=7.6,
            handletextpad=0.3,
            columnspacing=0.8,
        )

    fig.suptitle(
        "Kidney KPMP Extended Harmony Screen — Single-Cell UMAP Comparison (100,000 batch-balanced cells)",
        fontsize=13,
        fontweight="bold",
        y=0.992,
    )
    fig.subplots_adjust(left=0.22, right=0.985, top=0.96, bottom=0.09, hspace=0.14, wspace=0.06)
    out_pdf = OUT_DIR / "Kidney_KPMP_full_harmony_ext_screen_UMAP.pdf"
    fig.savefig(out_pdf, dpi=180)
    plt.close(fig)
    return out_pdf


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(DATA_DIR / "metrics_summary.csv")
    assert len(df) == 18, f"Expected 18 rows, got {len(df)}"
    frames = {cfg: pd.read_feather(DATA_DIR / f"{cfg}_display.feather") for cfg in UMAP_CONFIGS}
    p_metrics = plot_metrics(df)
    p_umap = plot_umap_grid(df, frames)
    print(f"Wrote {p_metrics}")
    print(f"Wrote {p_umap}")


if __name__ == "__main__":
    main()
