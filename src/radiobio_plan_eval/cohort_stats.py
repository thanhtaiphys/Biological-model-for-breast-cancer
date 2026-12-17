"""Multi-center radiotherapy cohort cleaning, age stratification, and summary tables."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import kruskal

AGE_BINS = [0, 39, 49, 59, 69, 150]
AGE_LABELS = ["<40", "40-49", "50-59", "60-69", ">=70"]


def assign_age_groups(
    df: pd.DataFrame,
    *,
    age_col: str = "Age",
    values_are_birth_year: bool = False,
    reference_year: int = 2025,
) -> pd.DataFrame:
    """Add an ordered `AgeGroup` column safely handling either age in years or birth year."""
    out = df.copy()
    if out.empty or age_col not in out.columns:
        out["AgeGroup"] = pd.Series(dtype="object")
        return out
    numeric_val = pd.to_numeric(out[age_col], errors="coerce")
    age_years = (float(reference_year) - numeric_val) if values_are_birth_year else numeric_val
    out["AgeGroup"] = pd.cut(age_years, bins=AGE_BINS, labels=AGE_LABELS, right=True)
    return out


def summarize_cohort_by_group(
    df: pd.DataFrame,
    group_col: str,
    metrics: list[str] | tuple[str, ...],
) -> pd.DataFrame:
    """Compute Mean, SD, Median, IQR, N, and Kruskal-Wallis p-value across cohort groups."""
    cols = ["Metric", "Group", "N", "Mean", "SD", "Median", "Q1", "Q3", "IQR", "Kruskal_p"]
    if df.empty or group_col not in df.columns:
        return pd.DataFrame(columns=cols)

    rows: list[dict[str, object]] = []
    for metric in metrics:
        if metric not in df.columns:
            continue
        sub = df[[group_col, metric]].dropna()
        if sub.empty:
            continue
        groups_arrays = [
            g[metric].astype(float).to_numpy()
            for _, g in sub.groupby(group_col, observed=True)
            if len(g) > 0
        ]
        if len(groups_arrays) >= 2 and np.unique(np.concatenate(groups_arrays)).size >= 2:
            try:
                _, kw_p = kruskal(*groups_arrays)
                kw_p_val = float(kw_p)
            except ValueError:
                kw_p_val = float("nan")
        else:
            kw_p_val = float("nan")

        for grp, g in sub.groupby(group_col, observed=True):
            vals = g[metric].astype(float)
            q1 = float(vals.quantile(0.25))
            q3 = float(vals.quantile(0.75))
            rows.append(
                {
                    "Metric": metric,
                    "Group": str(grp),
                    "N": int(len(vals)),
                    "Mean": round(float(vals.mean()), 4),
                    "SD": round(float(vals.std()), 4) if len(vals) > 1 else 0.0,
                    "Median": round(float(vals.median()), 4),
                    "Q1": round(q1, 4),
                    "Q3": round(q3, 4),
                    "IQR": round(q3 - q1, 4),
                    "Kruskal_p": round(kw_p_val, 6) if not pd.isna(kw_p_val) else float("nan"),
                }
            )
    return pd.DataFrame(rows, columns=cols) if not rows else pd.DataFrame(rows)


def write_physical_dose_table(
    df: pd.DataFrame,
    output_path: str | Path,
    *,
    group_col: str = "Site",
    metrics: tuple[str, ...] = ("PTV_Dmean", "PTV_HI", "PTV_CI", "PTV_TCP"),
) -> Path:
    """Write a clean ASCII summary table (`Mean +/- SD`) grouped by center/site."""
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    avail = [m for m in metrics if m in df.columns]

    lines = ["Summary of Dosimetric & Radiobiological Metrics by Site"]
    sep = "=" * (14 + 23 * len(avail))
    lines.append(sep)
    header = f"{group_col:12s} | " + " | ".join(f"{m:^20s}" for m in avail)
    lines.append(header)
    lines.append("-" * len(header))

    if not df.empty and group_col in df.columns:
        for grp, sub in df.groupby(group_col, observed=True):
            cells = []
            for m in avail:
                vals = pd.to_numeric(sub[m], errors="coerce").dropna()
                if vals.empty:
                    cells.append(f"{'N/A':^20s}")
                else:
                    std = float(vals.std()) if len(vals) > 1 else 0.0
                    cells.append(f"{float(vals.mean()):8.3f} +/- {std:7.3f}")
            lines.append(f"{str(grp):12s} | " + " | ".join(cells))

    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out
