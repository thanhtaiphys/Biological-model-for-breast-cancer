"""Radiobiological parameter presets for breast and multi-site radiotherapy evaluation."""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class TumorModelParams:
    """Linear-Quadratic + Empirical TCP + gEUD parameters for a target volume (PTV)."""

    alpha_beta_gy: float
    d50_eqd2_gy: float
    gamma50: float
    eud_a: float


@dataclass(frozen=True)
class OarModelParams:
    """Linear-Quadratic + Lyman-Kutcher-Burman (LKB) NTCP parameters for an OAR."""

    alpha_beta_gy: float
    td50_eqd2_gy: float
    m: float
    n: float


@dataclass(frozen=True)
class SitePreset:
    """Bundled tumor and OAR radiobiological parameter preset."""

    preset_id: str
    description: str
    tumor: TumorModelParams
    oars: dict[str, OarModelParams]


# Exact parameters preserved from legacy maincode.py (lines 109-128) for strict reproducibility.
# Note: legacy eud_a = +26.5 is preserved here ONLY for retrospective traceability; see
# docs/SCIENTIFIC_AUDIT_NOTES.md regarding negative gEUD a values for tumors.
PRESET_LEGACY_MULTISITE = SitePreset(
    preset_id="legacy_multisite",
    description="Exact parameters from original 2025 maincode.py (pelvic OARs + empirical PTV).",
    tumor=TumorModelParams(
        alpha_beta_gy=5.0,
        d50_eqd2_gy=30.89,
        gamma50=0.338,
        eud_a=26.5,
    ),
    oars={
        "Bladder": OarModelParams(alpha_beta_gy=8.0, td50_eqd2_gy=80.0, m=0.19, n=0.01),
        "Bowel": OarModelParams(alpha_beta_gy=3.0, td50_eqd2_gy=80.0, m=0.13, n=0.09),
        "FemurL": OarModelParams(alpha_beta_gy=6.0, td50_eqd2_gy=65.0, m=0.12, n=0.25),
        "FemurR": OarModelParams(alpha_beta_gy=6.0, td50_eqd2_gy=65.0, m=0.12, n=0.25),
    },
)

# Literature-aligned breast radiotherapy preset (QUANTEC / Okunieff / Niemierko)
PRESET_BREAST_QUANTEC = SitePreset(
    preset_id="breast_quantec",
    description="Standard breast radiotherapy preset (alpha/beta=4 Gy tumor, negative tumor gEUD a=-7.2, QUANTEC lung/heart LKB).",
    tumor=TumorModelParams(
        alpha_beta_gy=4.0,
        d50_eqd2_gy=30.89,
        gamma50=1.3,
        eud_a=-7.2,
    ),
    oars={
        "Lung_Ipsilateral": OarModelParams(alpha_beta_gy=3.0, td50_eqd2_gy=24.5, m=0.35, n=0.87),
        "Lung_Contralateral": OarModelParams(alpha_beta_gy=3.0, td50_eqd2_gy=24.5, m=0.35, n=0.87),
        "Heart": OarModelParams(alpha_beta_gy=3.0, td50_eqd2_gy=48.0, m=0.10, n=0.35),
    },
)

PRESETS: dict[str, SitePreset] = {
    PRESET_LEGACY_MULTISITE.preset_id: PRESET_LEGACY_MULTISITE,
    PRESET_BREAST_QUANTEC.preset_id: PRESET_BREAST_QUANTEC,
}


def get_preset(preset_id: str) -> SitePreset:
    """Retrieve a named radiobiological parameter preset."""
    key = preset_id.strip().lower()
    if key not in PRESETS:
        raise ValueError(f"Unknown preset '{preset_id}'. Valid presets: {', '.join(sorted(PRESETS))}")
    return PRESETS[key]
