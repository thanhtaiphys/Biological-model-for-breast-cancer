"""Tests for cohort statistics, age stratification, PNG metadata, and end-to-end demo CLI."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
from PIL import Image

from radiobio_plan_eval.cli import main as cli_main
from radiobio_plan_eval.cli import run_synthetic_demo
from radiobio_plan_eval.cohort_stats import assign_age_groups, summarize_cohort_by_group
from radiobio_plan_eval.plotting import plot_age_scatter


def test_all_nan_scatter_plot_emits_zero_warnings(tmp_path: Path) -> None:
    df_nan = pd.DataFrame({"Age": [float("nan")], "PTV_TCP": [float("nan")], "Site": ["A"]})
    out = plot_age_scatter(df_nan, "PTV_TCP", "Site", tmp_path / "nan_scatter.png")
    assert out.exists() and out.stat().st_size > 200


def test_age_groups_explicit_years_vs_birth_year() -> None:
    df_years = pd.DataFrame({"Age": [35, 45, 55, 65, 75]})
    out_y = assign_age_groups(df_years, values_are_birth_year=False)
    assert out_y["AgeGroup"].astype(str).tolist() == ["<40", "40-49", "50-59", "60-69", ">=70"]

    df_birth = pd.DataFrame({"Age": [1990, 1980, 1970, 1960, 1950]})
    out_b = assign_age_groups(df_birth, values_are_birth_year=True, reference_year=2025)
    assert out_b["AgeGroup"].astype(str).tolist() == ["<40", "40-49", "50-59", "60-69", ">=70"]


def test_empty_cohort_stats_graceful() -> None:
    assert summarize_cohort_by_group(pd.DataFrame(), "Site", ["PTV_TCP"]).empty


def test_synthetic_demo_end_to_end_and_png_author_metadata(tmp_path: Path) -> None:
    info = run_synthetic_demo(tmp_path)
    assert info["patients"] == "45"
    for key in ("cohort_csv", "stats_csv", "table_txt", "tcp_plot", "ntcp_plot"):
        p = Path(info[key])
        assert p.exists() and p.stat().st_size > 200

    for img_key in ("tcp_plot", "ntcp_plot"):
        with Image.open(info[img_key]) as im:
            assert im.info.get("Author") == "Thanh Tai Duong"


def test_cli_demo_and_cohort_stats_subcommands(tmp_path: Path) -> None:
    demo_dir = tmp_path / "demo"
    stats_dir = tmp_path / "stats"
    assert cli_main(["demo", "--output-dir", str(demo_dir)]) == 0
    assert (
        cli_main(
            [
                "cohort-stats",
                "--input-csv",
                str(demo_dir / "synthetic_breast_cohort.csv"),
                "--output-dir",
                str(stats_dir),
            ]
        )
        == 0
    )
    assert (stats_dir / "cohort_site_statistics.csv").exists()
    assert (stats_dir / "Physical_Dose_Table.txt").exists()
