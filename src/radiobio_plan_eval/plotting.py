"""Pure-Matplotlib 300 DPI cohort boxplots and scatter visualizations (zero Seaborn fragility)."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OKABE_ITO = ("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9")


def _save_fig(fig: plt.Figure, output_path: str | Path, dpi: int = 300) -> Path:
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    suffix = out.suffix.lower()
    meta: dict[str, str] | None = None
    if suffix == ".png":
        meta = {"Author": "Thanh Tai Duong", "Software": "radiobio-plan-eval"}
    elif suffix == ".pdf":
        meta = {"Author": "Thanh Tai Duong", "Creator": "Thanh Tai Duong"}
    fig.savefig(out, dpi=dpi, bbox_inches="tight", metadata=meta)
    plt.close(fig)
    return out


def plot_group_boxplot(
    df: pd.DataFrame,
    group_col: str,
    metric_col: str,
    output_path: str | Path,
    *,
    title: str | None = None,
    ylabel: str | None = None,
    dpi: int = 300,
) -> Path:
    """Plot a colorblind-safe grouped boxplot with jittered cohort points."""
    fig, ax = plt.subplots(figsize=(9.5, 5.6), layout="constrained")
    if not df.empty and group_col in df.columns and metric_col in df.columns:
        sub = df[[group_col, metric_col]].dropna()
        groups = [str(g) for g in sub[group_col].unique()]
        series = [sub[sub[group_col].astype(str) == g][metric_col].astype(float).to_numpy() for g in groups]

        if series:
            bp = ax.boxplot(
                series,
                positions=range(len(groups)),
                widths=0.52,
                patch_artist=True,
                showfliers=False,
                medianprops={"color": "#ffffff", "linewidth": 1.8},
                whiskerprops={"color": "#334155", "linewidth": 1.1},
                capprops={"color": "#334155", "linewidth": 1.1},
            )
            rng = np.random.default_rng(2025)
            for idx, (box, vals) in enumerate(zip(bp["boxes"], series, strict=True)):
                col = OKABE_ITO[idx % len(OKABE_ITO)]
                box.set_facecolor(col)
                box.set_edgecolor("#1e293b")
                box.set_alpha(0.82)
                jitter = rng.uniform(-0.11, 0.11, size=vals.size)
                ax.scatter(
                    np.full(vals.size, idx) + jitter,
                    vals,
                    color=col,
                    edgecolors="#0f172a",
                    linewidths=0.45,
                    s=22,
                    alpha=0.72,
                    zorder=4,
                )
            ax.set_xticks(range(len(groups)))
            ax.set_xticklabels(groups)

    ax.set_title(title or f"{metric_col.replace('_', ' ')} Distribution by {group_col}", fontsize=13, fontweight="bold")
    ax.set_xlabel(group_col, fontsize=11, fontweight="semibold")
    ax.set_ylabel(ylabel or metric_col.replace("_", " "), fontsize=11, fontweight="semibold")
    ax.grid(True, axis="y", linestyle="--", linewidth=0.5, alpha=0.55)
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    return _save_fig(fig, output_path, dpi=dpi)


def plot_age_scatter(
    df: pd.DataFrame,
    metric_col: str,
    hue_col: str,
    output_path: str | Path,
    *,
    age_col: str = "Age",
    dpi: int = 300,
) -> Path:
    """Plot Age vs. radiobiological metric stratified by center or sex."""
    fig, ax = plt.subplots(figsize=(9.5, 5.6), layout="constrained")
    if not df.empty and {age_col, metric_col, hue_col}.issubset(df.columns):
        sub = df[[age_col, metric_col, hue_col]].dropna()
        if not sub.empty:
            for idx, (grp, gdf) in enumerate(sub.groupby(hue_col, observed=True)):
                ax.scatter(
                    gdf[age_col].astype(float),
                    gdf[metric_col].astype(float),
                    label=str(grp),
                    color=OKABE_ITO[idx % len(OKABE_ITO)],
                    edgecolors="#0f172a",
                    linewidths=0.45,
                    s=36,
                    alpha=0.82,
                )
            ax.legend(title=hue_col, frameon=True, loc="best")

    ax.set_title(f"Age vs. {metric_col.replace('_', ' ')} by {hue_col}", fontsize=13, fontweight="bold")
    ax.set_xlabel("Age (years)", fontsize=11, fontweight="semibold")
    ax.set_ylabel(metric_col.replace("_", " "), fontsize=11, fontweight="semibold")
    ax.grid(True, linestyle="--", linewidth=0.5, alpha=0.55)
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    return _save_fig(fig, output_path, dpi=dpi)
