"""Single-pass DICOM RTSTRUCT / RTDOSE radiobiological plan evaluator.

Fixes critical bugs from legacy `maincode.py`:
- Fixes copy-paste bug where `FemurR` accidentally read `FemurL_name` (line 219).
- Computes each ROI's DVH exactly ONCE instead of re-parsing DICOM files 2-3x per ROI.
- Guards missing ROIs cleanly (no `UnboundLocalError`).
- Computes dimensionally valid Paddick Conformity Index from absolute volumes (cc)
  rather than summing incompatible organ percentages.
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any

import numpy as np

from radiobio_plan_eval.config import PRESET_LEGACY_MULTISITE, SitePreset
from radiobio_plan_eval.models import (
    compute_bed,
    compute_geud,
    compute_homogeneity_index,
    compute_ntcp_lkb,
    compute_paddick_ci,
    compute_tcp_empirical,
    physical_to_eqd2,
)

logger = logging.getLogger(__name__)


def evaluate_dicom_plan(
    rs_path: str | Path,
    rd_path: str | Path,
    *,
    site: str,
    patient_id: str,
    age_years: float | None,
    sex: str,
    dose_total_gy: float,
    dose_per_fraction_gy: float,
    ptv_name: str,
    oar_structure_map: dict[str, str],
    preset: SitePreset = PRESET_LEGACY_MULTISITE,
) -> dict[str, Any]:
    """Evaluate PTV + OAR physical DVH metrics, BED, gEUD, TCP, and LKB NTCP in a single pass."""
    from dicompylercore import dicomparser, dvhcalc

    rs = Path(rs_path)
    rd = Path(rd_path)
    if not rs.is_file() or not rd.is_file():
        raise FileNotFoundError(f"Missing DICOM file(s): RS={rs}, RD={rd}")

    rt_struct = dicomparser.DicomParser(str(rs))
    rt_dose = dicomparser.DicomParser(str(rd))
    structures = rt_struct.GetStructures()
    name_to_id = {info["name"]: info["id"] for info in structures.values()}

    n_fx = max(1, int(round(dose_total_gy / dose_per_fraction_gy)))

    record: dict[str, Any] = {
        "Site": site,
        "ID": patient_id,
        "Age": age_years,
        "Sex": sex,
        "dose_total": dose_total_gy,
        "dose_per_frac": dose_per_fraction_gy,
    }

    def _dvh_for(struct_name: str):
        roi_id = name_to_id.get(struct_name)
        if roi_id is None:
            logger.warning("ROI '%s' not found for patient %s.", struct_name, patient_id)
            return None
        try:
            return dvhcalc.get_dvh(rt_struct.ds, rt_dose.ds, roi_id)
        except Exception as exc:
            logger.warning("DVH extraction failed for %s (%s): %s", patient_id, struct_name, exc)
            return None

    # 1. Target (PTV) — single DVH lookup
    cdvh_ptv = _dvh_for(ptv_name)
    ptv_v95_cc: float | None = None
    ptv_vol_cc: float | None = None
    if cdvh_ptv is not None and cdvh_ptv.volume > 0:
        ddvh = cdvh_ptv.differential
        mid_bins = 0.5 * (ddvh.bins[:-1] + ddvh.bins[1:])
        counts = np.asarray(ddvh.counts, dtype=np.float64)
        eqd2_bins = physical_to_eqd2(mid_bins, n_fx, preset.tumor.alpha_beta_gy)

        ptv_vol_cc = float(cdvh_ptv.volume)
        d2 = float(cdvh_ptv.D2.value)
        d90 = float(cdvh_ptv.D90.value)
        d98 = float(cdvh_ptv.D98.value)
        v100_pct = float(cdvh_ptv.volume_constraint(dose_total_gy).value) / ptv_vol_cc * 100.0
        ptv_v95_cc = float(cdvh_ptv.volume_constraint(0.95 * dose_total_gy).value)
        dmean = float(cdvh_ptv.mean)

        record.update(
            {
                "PTV_volume": ptv_vol_cc,
                "PTV_D90": d90,
                "PTV_D98": d98,
                "PTV_V100": v100_pct,
                "PTV_Dmean": dmean,
                "PTV_HI": compute_homogeneity_index(d2, d98, dose_total_gy),
                "PTV_BED": compute_bed(dmean, dose_per_fraction_gy, preset.tumor.alpha_beta_gy),
                "PTV_EUD": compute_geud(eqd2_bins, counts, preset.tumor.eud_a),
                "PTV_TCP": compute_tcp_empirical(
                    mid_bins,
                    counts,
                    n_fx,
                    preset.tumor.alpha_beta_gy,
                    preset.tumor.d50_eqd2_gy,
                    preset.tumor.gamma50,
                ),
            }
        )
    else:
        for k in ("PTV_volume", "PTV_D90", "PTV_D98", "PTV_V100", "PTV_Dmean", "PTV_HI", "PTV_BED", "PTV_EUD", "PTV_TCP"):
            record[k] = float("nan")

    # 2. OARs — correctly maps EACH canonical key (e.g., FemurL vs FemurR) to its own DICOM name
    oar_v95_cc_sum = 0.0
    for canonical_oar, dicom_roi_name in oar_structure_map.items():
        cdvh = _dvh_for(dicom_roi_name)
        oar_params = preset.oars.get(canonical_oar)
        if cdvh is not None and cdvh.volume > 0:
            ddvh = cdvh.differential
            mid_bins = 0.5 * (ddvh.bins[:-1] + ddvh.bins[1:])
            counts = np.asarray(ddvh.counts, dtype=np.float64)
            vol = float(cdvh.volume)
            oar_v95_cc_sum += float(cdvh.volume_constraint(0.95 * dose_total_gy).value)
            ntcp = (
                compute_ntcp_lkb(
                    mid_bins,
                    counts,
                    n_fx,
                    oar_params.alpha_beta_gy,
                    oar_params.td50_eqd2_gy,
                    oar_params.m,
                    oar_params.n,
                )
                if oar_params is not None
                else float("nan")
            )
            record.update(
                {
                    f"{canonical_oar}_volume": vol,
                    f"{canonical_oar}_D90": float(cdvh.D90.value),
                    f"{canonical_oar}_D98": float(cdvh.D98.value),
                    f"{canonical_oar}_V100": float(cdvh.volume_constraint(dose_total_gy).value) / vol * 100.0,
                    f"{canonical_oar}_Dmean": float(cdvh.mean),
                    f"{canonical_oar}_NTCP": ntcp,
                }
            )
        else:
            for suf in ("volume", "D90", "D98", "V100", "Dmean", "NTCP"):
                record[f"{canonical_oar}_{suf}"] = float("nan")

    # 3. Dimensionally valid Paddick CI proxy using absolute irradiated volumes (cc)
    if ptv_vol_cc is not None and ptv_v95_cc is not None:
        v_piv_cc = ptv_v95_cc + oar_v95_cc_sum
        record["PTV_CI"] = compute_paddick_ci(ptv_v95_cc, ptv_vol_cc, v_piv_cc)
    else:
        record["PTV_CI"] = float("nan")

    return record
