"""Unified CLI (`radiobio-eval`) for radiobiological cohort analytics & zero-PHI synthetic demo."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from radiobio_plan_eval.cohort_stats import (
    assign_age_groups,
    summarize_cohort_by_group,
    write_physical_dose_table,
)
from radiobio_plan_eval.config import PRESET_BREAST_QUANTEC
from radiobio_plan_eval.models import (
    compute_bed,
    compute_geud,
    compute_homogeneity_index,
    compute_ntcp_lkb,
    compute_paddick_ci,
    compute_tcp_empirical,
    physical_to_eqd2,
)
from radiobio_plan_eval.plotting import plot_age_scatter, plot_group_boxplot


def run_synthetic_demo(output_dir: Path, seed: int = 2026) -> dict[str, str]:
    """Generate a zero-PHI synthetic 3-center breast radiotherapy cohort and run full analytics."""
    rng = np.random.default_rng(seed)
    output_dir.mkdir(parents=True, exist_ok=True)
    preset = PRESET_BREAST_QUANTEC

    centers = ("Center_A", "Center_B", "Center_C")
    records = []
    n_fx = 25
    d_rx = 50.0
    d_fx = d_rx / n_fx

    for c_idx, center in enumerate(centers):
        for p in range(15):
            pid = f"{center}_P{p + 1:02d}"
            age = int(rng.integers(34, 76))
            # Synthetic PTV differential DVH around 50 Gy
            ptv_bins = np.linspace(46.0, 53.5, 30)
            ptv_mean_shift = 50.2 + 0.35 * c_idx + rng.normal(0, 0.5)
            ptv_vols = np.exp(-0.5 * ((ptv_bins - ptv_mean_shift) / 1.1) ** 2)
            ptv_vols = ptv_vols / ptv_vols.sum() * float(rng.uniform(450.0, 950.0))

            eqd2_ptv = physical_to_eqd2(ptv_bins, n_fx, preset.tumor.alpha_beta_gy)
            ptv_dmean = float(np.sum(ptv_bins * ptv_vols) / np.sum(ptv_vols))
            ptv_d2 = float(np.quantile(ptv_bins, 0.96))
            ptv_d98 = float(np.quantile(ptv_bins, 0.06))
            ptv_vol = float(np.sum(ptv_vols))
            tv_piv = ptv_vol * float(rng.uniform(0.92, 0.98))
            v_piv = tv_piv * float(rng.uniform(1.06, 1.24))

            # Synthetic ipsilateral lung & heart DVHs
            lung_bins = np.linspace(0.5, 42.0, 30)
            lung_vols = np.exp(-lung_bins / float(rng.uniform(7.5, 11.0 + c_idx)))
            heart_bins = np.linspace(0.2, 24.0, 30)
            heart_vols = np.exp(-heart_bins / float(rng.uniform(3.2, 5.2 + 0.5 * c_idx)))

            lung_p = preset.oars["Lung_Ipsilateral"]
            heart_p = preset.oars["Heart"]

            records.append(
                {
                    "Site": center,
                    "ID": pid,
                    "Age": age,
                    "Sex": "F",
                    "dose_total": d_rx,
                    "dose_per_frac": d_fx,
                    "PTV_volume": round(ptv_vol, 2),
                    "PTV_Dmean": round(ptv_dmean, 3),
                    "PTV_HI": round(compute_homogeneity_index(ptv_d2, ptv_d98, d_rx), 4),
                    "PTV_CI": round(compute_paddick_ci(tv_piv, ptv_vol, v_piv), 4),
                    "PTV_BED": round(compute_bed(ptv_dmean, d_fx, preset.tumor.alpha_beta_gy), 3),
                    "PTV_EUD": round(compute_geud(eqd2_ptv, ptv_vols, preset.tumor.eud_a), 3),
                    "PTV_TCP": round(
                        compute_tcp_empirical(
                            ptv_bins,
                            ptv_vols,
                            n_fx,
                            preset.tumor.alpha_beta_gy,
                            preset.tumor.d50_eqd2_gy,
                            preset.tumor.gamma50,
                        ),
                        5,
                    ),
                    "Lung_Ipsilateral_NTCP": round(
                        compute_ntcp_lkb(
                            lung_bins,
                            lung_vols,
                            n_fx,
                            lung_p.alpha_beta_gy,
                            lung_p.td50_eqd2_gy,
                            lung_p.m,
                            lung_p.n,
                        ),
                        5,
                    ),
                    "Heart_NTCP": round(
                        compute_ntcp_lkb(
                            heart_bins,
                            heart_vols,
                            n_fx,
                            heart_p.alpha_beta_gy,
                            heart_p.td50_eqd2_gy,
                            heart_p.m,
                            heart_p.n,
                        ),
                        6,
                    ),
                }
            )

    df = assign_age_groups(pd.DataFrame(records), age_col="Age", values_are_birth_year=False)
    cohort_csv = output_dir / "synthetic_breast_cohort.csv"
    df.to_csv(cohort_csv, index=False)

    stats_df = summarize_cohort_by_group(
        df,
        "Site",
        ("PTV_TCP", "Lung_Ipsilateral_NTCP", "Heart_NTCP", "PTV_CI", "PTV_HI"),
    )
    stats_csv = output_dir / "synthetic_breast_site_stats.csv"
    stats_df.to_csv(stats_csv, index=False)

    table_txt = write_physical_dose_table(
        df,
        output_dir / "synthetic_physical_dose_table.txt",
        metrics=("PTV_Dmean", "PTV_HI", "PTV_CI", "PTV_TCP", "Lung_Ipsilateral_NTCP"),
    )
    tcp_plot = plot_group_boxplot(
        df,
        "Site",
        "PTV_TCP",
        output_dir / "synthetic_tcp_by_site.png",
        title="Synthetic Multi-Center Breast Cohort: PTV TCP by Center",
        ylabel="Tumor Control Probability (TCP, 0–1)",
    )
    ntcp_plot = plot_age_scatter(
        df,
        "Lung_Ipsilateral_NTCP",
        "Site",
        output_dir / "synthetic_lung_ntcp_vs_age.png",
    )

    return {
        "cohort_csv": str(cohort_csv),
        "stats_csv": str(stats_csv),
        "table_txt": str(table_txt),
        "tcp_plot": str(tcp_plot),
        "ntcp_plot": str(ntcp_plot),
        "patients": str(len(df)),
    }


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="radiobio-eval",
        description="Radiobiological plan evaluation (EQD2, BED, gEUD, TCP, LKB NTCP) & cohort analytics.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_demo = sub.add_parser("demo", help="Run a zero-PHI synthetic multi-center breast radiotherapy demo.")
    p_demo.add_argument("--output-dir", type=Path, default=Path("outputs/demo_breast_radiobio"))

    p_stats = sub.add_parser("cohort-stats", help="Run multi-center statistics & plots on an evaluated CSV.")
    p_stats.add_argument("--input-csv", required=True, type=Path)
    p_stats.add_argument("--output-dir", type=Path, default=Path("outputs/cohort_stats"))
    p_stats.add_argument("--birth-year", action="store_true", help="Treat 'Age' column as birth year.")
    p_stats.add_argument("--reference-year", type=int, default=2025)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command == "demo":
        print(json.dumps(run_synthetic_demo(args.output_dir), indent=2))
        return 0

    if args.command == "cohort-stats":
        df = pd.read_csv(args.input_csv)
        df = assign_age_groups(
            df,
            age_col="Age",
            values_are_birth_year=args.birth_year,
            reference_year=args.reference_year,
        )
        args.output_dir.mkdir(parents=True, exist_ok=True)
        metric_candidates = [
            c
            for c in ("PTV_TCP", "PTV_CI", "PTV_HI", "Bladder_NTCP", "Bowel_NTCP", "FemurL_NTCP", "FemurR_NTCP", "Lung_Ipsilateral_NTCP", "Heart_NTCP")
            if c in df.columns
        ]
        stats = summarize_cohort_by_group(df, "Site", metric_candidates)
        stats.to_csv(args.output_dir / "cohort_site_statistics.csv", index=False)
        write_physical_dose_table(df, args.output_dir / "Physical_Dose_Table.txt")
        for col in metric_candidates[:4]:
            plot_group_boxplot(df, "Site", col, args.output_dir / f"{col}_by_site.png")
        print(f"[radiobio-eval] Saved cohort statistics & plots -> {args.output_dir}")
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
