# Scientific & Software Integrity Audit Notes (`v2.0.0`)

This document records the five scientific, dosimetric, and software engineering findings identified during the VMPRI-SQMS modernization of `Biological-model-for-breast-cancer` (`radiobio-plan-eval` v2.0.0), with original scripts preserved untouched on `backup/original-pre-vmpri-2026-12-17`.

---

## 1. Copy-Paste Bug Fixed in Right Femoral Head DVH Extraction

- **Original `maincode.py` (lines 219 & 291):** The `# Femur Right` block mistakenly checked `if (structure_data[idnumber]['name'] == FemurL_name)` instead of `FemurR_name`, and the test block assigned `FemurR_name = 'FemoralHead_L'`. Consequently, `FemurR` volume and DVH metrics (`D90`, `D98`, `V100`, `Dmean`) duplicated the left femoral head.
- **Fix in `v2.0.0`:** `evaluate_dicom_plan` iterates explicitly over an `oar_structure_map` (`{"FemurL": "FemoralHead_L", "FemurR": "FemoralHead_R", ...}`), mapping each canonical OAR to its own DICOM structure and computing each DVH exactly once (eliminating redundant 2–3× DICOM re-reads).

## 2. Conformity Index Dimensional Audit (Percentage Sum vs. Paddick Volume CI)

- **Original `maincode.py` (lines 230–236):** Computed `VRI = PTV_V95% + Bladder_V95% + Bowel_V95% + FemurL_V95% + FemurR_V95%`, summing relative percentages across organs of unequal volumes.
- **Fix in `v2.0.0`:** `compute_paddick_ci` implements Paddick's dimensionally consistent volume formula (Paddick 2000):
  $$CI_{\text{Paddick}} = \frac{(TV_{\text{PIV}})^2}{TV \times V_{\text{PIV}}}$$
  using absolute volumes in $\text{cm}^3$. *(Note: in `evaluate_dicom_plan`, when an external body contour is not supplied, `V_PIV` is approximated by `PTV_V95 + sum(OAR_V95)` in $\text{cm}^3$; this contoured-OAR proxy omits uncontoured external tissue and assumes non-overlapping structures.)*

## 3. Tumor gEUD Parameter `a` Sign Audit & Parameter Presets

- **Original `maincode.py` (line 112):** Used positive `a_par_PVT = 26.5` for the target volume alongside pelvic OAR parameters (`Bladder`, `Bowel`, `FemurL`, `FemurR`). Under Niemierko's gEUD formalism (1999), tumors require $a < 0$ (cold-spot dominance, e.g., $a \approx -7.2$ to $-10$), whereas $a > 0$ models serial normal-tissue hotspots.
- **Resolution (Zero Silent Alteration):** Both presets are explicitly exposed in `config.py`:
  - `PRESET_LEGACY_MULTISITE` preserves the exact original 2025 parameter values for strict retrospective traceability.
  - `PRESET_BREAST_QUANTEC` provides literature-aligned breast parameters ($\alpha/\beta = 4\text{ Gy}$, tumor $a = -7.2$, QUANTEC ipsilateral/contralateral lung & heart LKB parameters).

## 4. Removal of Fragile External `pyradiobiology` Dependency & Runtime Crash Fixes

- Replaced `from pyradiobiology import *` (and misspelled `response_from_pysical_dose`) with self-contained, overflow-safe NumPy/SciPy equations cross-validated to machine precision against `vmpri_lib.radiobiology`.
- Eliminated `UnboundLocalError` when an ROI is absent, removed top-level test execution and local drive/folder references from import scope, fixed `stat_anaysis.py` / `mutisites` filename typos, and replaced Seaborn with pure-Matplotlib 300 DPI plotting.

## 5. Age vs. Birth-Year Column Clarification

- Original `stat_anaysis.py` computed `2025 - df['Age']` unconditionally, which assumes the `Age` column stores birth years rather than ages in years. `assign_age_groups` now takes an explicit boolean `values_are_birth_year` flag (defaulting to `False`, i.e., numeric ages in years) and configurable `reference_year`.
