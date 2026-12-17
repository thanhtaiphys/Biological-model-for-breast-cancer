"""Analytical unit tests for EQD2, BED, gEUD, Empirical TCP, LKB NTCP, HI, and Paddick CI."""

from __future__ import annotations

import math

import numpy as np
import pytest

from radiobio_plan_eval.models import (
    compute_bed,
    compute_geud,
    compute_homogeneity_index,
    compute_ntcp_lkb,
    compute_paddick_ci,
    compute_tcp_empirical,
    physical_to_eqd2,
)


def test_eqd2_and_bed_exact_fowler_identities() -> None:
    # 50 Gy in 25 fractions (2 Gy/fx) MUST have EQD2 == 50.0 Gy for ANY alpha/beta
    for ab in (3.0, 4.0, 5.0, 10.0):
        eq = physical_to_eqd2([50.0], n_fractions=25, alpha_beta_gy=ab)
        assert float(eq[0]) == pytest.approx(50.0, rel=1e-14)
    # Hypofractionated breast: 40.05 Gy in 15 fx (2.67 Gy/fx), alpha/beta = 4 Gy
    # BED = 40.05 * (1 + 2.67/4) = 66.783375 Gy; EQD2 = 40.05 * (4 + 2.67) / 6 = 44.52225 Gy
    assert compute_bed(40.05, 2.67, 4.0) == pytest.approx(66.783375, rel=1e-12)
    eq_hypo = physical_to_eqd2([40.05], n_fractions=15, alpha_beta_gy=4.0)
    assert float(eq_hypo[0]) == pytest.approx(44.52225, rel=1e-12)


def test_geud_serial_parallel_and_negative_tumor_coldspot_dominance() -> None:
    doses = np.array([10.0, 40.0, 50.0])
    vols = np.array([0.1, 0.4, 0.5])
    # Parallel (a = 1): exact weighted mean = 0.1*10 + 0.4*40 + 0.5*50 = 42.0 Gy
    assert compute_geud(doses, vols, a=1.0) == pytest.approx(42.0, rel=1e-12)
    # Serial (a = 100 -> Lens n = 0.01): overflow-safe, approaches D_max = 50 Gy
    g_serial = compute_geud(doses, vols, a=100.0)
    assert math.isfinite(g_serial) and 49.0 < g_serial <= 50.0
    # Tumor (a = -10): cold spot (10 Gy) dominates -> gEUD << D_mean
    g_tumor = compute_geud(doses, vols, a=-10.0)
    assert 10.0 <= g_tumor < 15.0
    # Zero-dose cold spot with a < 0 yields gEUD == 0.0
    assert compute_geud([0.0, 50.0], [0.05, 0.95], a=-10.0) == 0.0


def test_tcp_and_lkb_ntcp_exact_midpoint_properties() -> None:
    # Uniform 30.89 Gy in 2 Gy fractions (or exact EQD2=30.89) -> TCP == 0.5 at D == D50
    # Using 2 Gy/fx -> 15.445 fx not integer, so verify uniform physical dose whose EQD2 == 30.89
    nfx = 25
    ab = 4.0
    d_uniform = 50.0
    eqd2_val = float(physical_to_eqd2([d_uniform], nfx, ab)[0])
    assert compute_tcp_empirical([d_uniform], [1.0], nfx, ab, d50_eqd2_gy=eqd2_val, gamma50=1.3) == pytest.approx(
        0.5, abs=1e-12
    )
    assert compute_ntcp_lkb([d_uniform], [1.0], nfx, ab, td50_eqd2_gy=eqd2_val, m=0.2, n=0.5) == pytest.approx(
        0.5, abs=1e-12
    )


def test_homogeneity_and_paddick_conformity_index() -> None:
    assert compute_homogeneity_index(52.0, 48.0, 50.0) == pytest.approx(0.08, rel=1e-12)
    # Perfect conformation: TV_PIV == TV == V_PIV -> CI == 1.0
    assert compute_paddick_ci(500.0, 500.0, 500.0) == pytest.approx(1.0, rel=1e-12)
    # 95% coverage, V_PIV = 1.15 * TV -> CI = (0.95)^2 / 1.15
    assert compute_paddick_ci(475.0, 500.0, 575.0) == pytest.approx(0.95**2 / 1.15, rel=1e-12)
    assert math.isnan(compute_paddick_ci(100.0, 0.0, 100.0))
