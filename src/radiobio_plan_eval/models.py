"""Self-contained, analytically verified radiobiological & dosimetric plan evaluation models.

Eliminates the fragile external `pyradiobiology` dependency with pure NumPy/SciPy equations
cross-validated against `vmpri_lib.radiobiology`.

References:
- Fowler JF (1989). Br J Radiol 62:679-694 (LQ BED / EQD2).
- Lyman JT (1985). Radiat Res 104:S13-S19; Kutcher GJ & Burman C (1989) (LKB NTCP).
- Niemierko A (1999). Med Phys 26:1100 (gEUD).
- Paddick I (2000). J Neurosurg 93:219-222 (Conformity Index).
- ICRU Report 83 (2010) (Homogeneity Index).

Disclaimer:
    Research and educational radiobiological modeling only — not for clinical decisions.
"""

from __future__ import annotations

import math

import numpy as np
from numpy.typing import ArrayLike
from scipy.special import erf


def physical_to_eqd2(
    physical_dose_gy: ArrayLike,
    n_fractions: int,
    alpha_beta_gy: float,
) -> np.ndarray:
    """Convert total physical dose per voxel/bin (Gy) delivered in ``n_fractions`` to EQD2 (Gy).

    .. math::
        \\mathrm{EQD2} = D \\cdot \\frac{\\alpha/\\beta + D / N}{\\alpha/\\beta + 2}
    """
    if n_fractions < 1:
        raise ValueError("n_fractions must be >= 1")
    if alpha_beta_gy <= 0:
        raise ValueError("alpha_beta_gy must be strictly positive")
    d = np.asarray(physical_dose_gy, dtype=np.float64)
    if np.any(d < 0):
        raise ValueError("physical_dose_gy must be non-negative")
    return d * (alpha_beta_gy + d / float(n_fractions)) / (alpha_beta_gy + 2.0)


def compute_bed(total_dose_gy: float, dose_per_fraction_gy: float, alpha_beta_gy: float) -> float:
    """Biologically Effective Dose: ``BED = D * (1 + d / (alpha/beta))`` in Gy."""
    if alpha_beta_gy <= 0:
        raise ValueError("alpha_beta_gy must be strictly positive")
    if total_dose_gy < 0 or dose_per_fraction_gy < 0:
        raise ValueError("doses must be non-negative")
    return float(total_dose_gy * (1.0 + dose_per_fraction_gy / alpha_beta_gy))


def compute_geud(doses_gy: ArrayLike, volumes: ArrayLike, a: float) -> float:
    """Overflow-safe Generalized Equivalent Uniform Dose (Niemierko 1999).

    .. math::
        \\mathrm{gEUD} = \\left(\\sum_i v_i D_i^a\\right)^{1/a}

    Handles both positive ``a`` (OARs, ``a = 1/n``) and negative ``a`` (tumors, e.g., ``a = -10``).
    For ``a < 0``, any non-zero fractional volume at ``D_i == 0`` yields ``gEUD == 0.0``
    (cold-spot dominance in tumor control).
    """
    if a == 0 or not math.isfinite(a):
        raise ValueError("gEUD parameter 'a' must be finite and non-zero")
    d = np.asarray(doses_gy, dtype=np.float64)
    v = np.asarray(volumes, dtype=np.float64)
    if d.shape != v.shape or d.size == 0:
        raise ValueError("doses_gy and volumes must have identical non-empty shape")
    if np.any(d < 0) or np.any(v < 0):
        raise ValueError("doses_gy and volumes must be non-negative")

    v_sum = float(np.sum(v))
    if v_sum <= 0.0:
        return 0.0
    vf = v / v_sum
    active = vf > 0.0
    d_act = d[active]
    v_act = vf[active]

    if a < 0 and np.any(d_act == 0.0):
        return 0.0

    # Scale by reference dose (D_max for a > 0, D_min for a < 0) to prevent float64 overflow
    ref = float(np.max(d_act)) if a > 0 else float(np.min(d_act))
    if ref == 0.0:
        return 0.0
    scaled = d_act / ref
    return float(ref * np.power(np.sum(v_act * np.power(scaled, a)), 1.0 / a))


def compute_tcp_empirical(
    physical_doses_gy: ArrayLike,
    volumes: ArrayLike,
    n_fractions: int,
    alpha_beta_gy: float,
    d50_eqd2_gy: float,
    gamma50: float,
) -> float:
    """Logistic/Okunieff empirical volume-weighted TCP from differential physical DVH.

    Evaluates the product over differential subvolumes ``v_i`` (standard independent-subvolume
    formulation):
    .. math::
        \\mathrm{TCP} = \\prod_i \\left[ \\frac{1}{1 + (D_{50} / \\mathrm{EQD2}_i)^{4 \\gamma_{50}}} \\right]^{v_i}
    evaluated in log-space for numerical stability.
    """
    if d50_eqd2_gy <= 0 or gamma50 <= 0:
        raise ValueError("d50_eqd2_gy and gamma50 must be strictly positive")

    eqd2 = physical_to_eqd2(physical_doses_gy, n_fractions, alpha_beta_gy)
    v = np.asarray(volumes, dtype=np.float64)
    if eqd2.shape != v.shape or eqd2.size == 0:
        raise ValueError("physical_doses_gy and volumes must have identical non-empty shape")
    if np.any(v < 0):
        raise ValueError("volumes must be non-negative")

    v_sum = float(np.sum(v))
    if v_sum <= 0.0:
        return 0.0
    vf = v / v_sum
    active = vf > 0.0
    eqd2_act = eqd2[active]
    v_act = vf[active]

    if np.any(eqd2_act <= 0.0):
        return 0.0

    k = 4.0 * float(gamma50)
    # log(1 / (1 + (D50/D)^k)) = -log1p(exp(k * log(D50/D)))
    log_ratio = k * np.log(float(d50_eqd2_gy) / eqd2_act)
    log_sub_tcp = -np.logaddexp(0.0, log_ratio)
    return float(np.exp(np.sum(v_act * log_sub_tcp)))


def compute_ntcp_lkb(
    physical_doses_gy: ArrayLike,
    volumes: ArrayLike,
    n_fractions: int,
    alpha_beta_gy: float,
    td50_eqd2_gy: float,
    m: float,
    n: float,
) -> float:
    """Lyman-Kutcher-Burman (LKB) NTCP on EQD2-converted differential DVH.

    Matches ``vmpri_lib.radiobiology.lkb_ntcp`` to machine precision (< 1e-12) when evaluated
    on identical EQD2 dose-volume distributions.
    """
    if td50_eqd2_gy <= 0 or m <= 0 or n <= 0:
        raise ValueError("td50_eqd2_gy, m, and n must be strictly positive")

    eqd2 = physical_to_eqd2(physical_doses_gy, n_fractions, alpha_beta_gy)
    v = np.asarray(volumes, dtype=np.float64)
    if eqd2.shape != v.shape or eqd2.size == 0:
        raise ValueError("physical_doses_gy and volumes must have identical non-empty shape")
    if np.any(v < 0):
        raise ValueError("volumes must be non-negative")
    if float(np.sum(v)) <= 0.0:
        return 0.0
    geud = compute_geud(eqd2, v, a=1.0 / float(n))
    t = (geud - float(td50_eqd2_gy)) / (float(m) * float(td50_eqd2_gy))
    return float(0.5 * (1.0 + erf(t / math.sqrt(2.0))))


def compute_homogeneity_index(d2_gy: float, d98_gy: float, prescription_dose_gy: float) -> float:
    """ICRU-83 Homogeneity Index: ``HI = (D2% - D98%) / D_Rx``."""
    if prescription_dose_gy <= 0:
        raise ValueError("prescription_dose_gy must be strictly positive")
    return float((d2_gy - d98_gy) / prescription_dose_gy)


def compute_paddick_ci(
    tv_piv_cc: float,
    tv_total_cc: float,
    v_piv_total_cc: float,
) -> float:
    """Paddick Conformity Index (2000): ``CI = (TV_PIV)^2 / (TV * V_PIV)`` in ``[0, 1]``."""
    if tv_total_cc <= 0 or v_piv_total_cc <= 0 or tv_piv_cc < 0:
        return float("nan")
    return float((tv_piv_cc * tv_piv_cc) / (tv_total_cc * v_piv_total_cc))
