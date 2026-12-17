"""radiobio_plan_eval: Self-contained radiotherapy radiobiological plan evaluation package.

Implements EQD2, BED, generalized EUD (gEUD), empirical/logistic TCP, Lyman-Kutcher-Burman
(LKB) NTCP, Homogeneity Index (HI), Paddick Conformity Index (CI), single-pass DICOM DVH
evaluation, and multi-center cohort statistical visualization.

Author: Thanh-Tai Duong, Ph.D. (https://thanhtaiduong.com/)
License: MIT
"""

from radiobio_plan_eval.cohort_stats import (
    assign_age_groups,
    summarize_cohort_by_group,
    write_physical_dose_table,
)
from radiobio_plan_eval.config import (
    PRESET_BREAST_QUANTEC,
    PRESET_LEGACY_MULTISITE,
    OarModelParams,
    SitePreset,
    TumorModelParams,
    get_preset,
)
from radiobio_plan_eval.models import (
    compute_bed,
    compute_geud,
    compute_homogeneity_index,
    compute_ntcp_lkb,
    compute_paddick_ci,
    compute_tcp_empirical,
    physical_to_eqd2,
)

__version__ = "2.0.0"

__all__ = [
    "__version__",
    "TumorModelParams",
    "OarModelParams",
    "SitePreset",
    "PRESET_LEGACY_MULTISITE",
    "PRESET_BREAST_QUANTEC",
    "get_preset",
    "physical_to_eqd2",
    "compute_bed",
    "compute_geud",
    "compute_tcp_empirical",
    "compute_ntcp_lkb",
    "compute_homogeneity_index",
    "compute_paddick_ci",
    "assign_age_groups",
    "summarize_cohort_by_group",
    "write_physical_dose_table",
]
