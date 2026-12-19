# Biological-model-for-breast-cancer (`radiobio-plan-eval`) — Radiobiological Plan Evaluation (EQD2, BED, gEUD, TCP & LKB NTCP)

[![PyPI](https://img.shields.io/pypi/v/radiobio-plan-eval.svg)](https://pypi.org/project/radiobio-plan-eval/)
[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/thanhtaiphys/Biological-model-for-breast-cancer/blob/main/notebooks/quickstart_colab.ipynb)
[![CI](https://github.com/thanhtaiphys/Biological-model-for-breast-cancer/actions/workflows/ci.yml/badge.svg)](https://github.com/thanhtaiphys/Biological-model-for-breast-cancer/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-3776AB)](pyproject.toml)
[![Interactive BED/EQD2 Calculator](https://img.shields.io/badge/Interactive%20Lab-BED%20%26%20EQD2-0A66C2)](https://thanhtaiduong.com/bed-eqd2/)

Self-contained, analytically verified Python package and CLI for **radiobiological treatment plan evaluation** across **breast and multi-center radiotherapy cohorts** — computing **EQD2**, **BED**, overflow-safe **gEUD** (for both $a < 0$ tumors and $a > 0$ serial/parallel OARs), **Empirical TCP**, **Lyman–Kutcher–Burman (LKB) NTCP**, **ICRU-83 Homogeneity Index (HI)**, and **Paddick Conformity Index (CI)**.

---

## Key Capabilities

- **Zero fragile external radiobiology dependencies (`models.py`):** Pure NumPy/SciPy implementations of Fowler LQ (`BED`, `EQD2`), Niemierko `gEUD` (overflow-safe for both negative tumor $a$ and small serial OAR $n = 0.01$), volume-weighted Empirical TCP, LKB NTCP, ICRU-83 HI, and Paddick CI.
- **Explicit parameter presets (`config.py`):** Includes both `PRESET_BREAST_QUANTEC` (literature-aligned breast tumor & lung/heart parameters) and `PRESET_LEGACY_MULTISITE` (exact retrospective parameters from the original 2025 scripts).
- **Single-pass DICOM DVH evaluator (`dicom_eval.py`):** Parses each RTSTRUCT/RTDOSE ROI exactly once, fixes the legacy `FemurR` copy-paste mapping bug, and gracefully handles missing structures.
- **Multi-center cohort statistics & 300 DPI figures (`cohort_stats.py`, `plotting.py`):** Automated Kruskal–Wallis group comparisons, Median/IQR & Mean±SD summary tables, explicit age-in-years vs. birth-year stratification, and pure-Matplotlib colorblind-safe boxplots and scatter plots.
- **Zero-PHI synthetic demo & CI:** Run `radiobio-eval demo` end-to-end without clinical DICOM files.

For full methodological transparency — including audit fixes to `FemurR`, Conformity Index volume weighting, and tumor gEUD $a$-parameter sign — see [`docs/SCIENTIFIC_AUDIT_NOTES.md`](docs/SCIENTIFIC_AUDIT_NOTES.md).

---

## Repository Architecture

```text
Biological-model-for-breast-cancer/
├── src/radiobio_plan_eval/
│   ├── config.py          # Typed Tumor/OAR presets (breast_quantec & legacy_multisite)
│   ├── models.py          # Pure NumPy/SciPy EQD2, BED, gEUD, TCP, LKB NTCP, HI & Paddick CI
│   ├── dicom_eval.py      # Single-pass DICOM RTSTRUCT/RTDOSE evaluator
│   ├── cohort_stats.py    # Multi-center cohort summaries, Kruskal-Wallis & age stratification
│   ├── plotting.py        # Pure-Matplotlib 300 DPI colorblind-safe boxplots & scatter plots
│   └── cli.py             # Unified `radiobio-eval` CLI (`demo`, `cohort-stats`)
├── tests/                 # Analytical, Fowler EQD2/BED, gEUD, cohort & CLI tests
├── benchmarks/            # DVH radiobiological throughput benchmark
├── docs/                  # VMPRI-SQMS Scientific & Software Integrity Audit Notes
├── .github/workflows/     # Multi-version Python 3.10–3.13 CI (ruff + pytest + demo)
├── CITATION.cff           # Machine-readable academic citation metadata
├── LICENSE                # MIT License
└── pyproject.toml         # PEP 621 / PEP 639 package configuration
```

---

## Installation

Install directly from [PyPI](https://pypi.org/project/radiobio-plan-eval/):

```bash
pip install radiobio-plan-eval

# With DICOM RTSTRUCT / RTDOSE support
pip install "radiobio-plan-eval[dicom]"
```

Or install from source for development:

```bash
git clone https://github.com/thanhtaiphys/Biological-model-for-breast-cancer.git
cd Biological-model-for-breast-cancer

# Core radiobiological modeling, cohort statistics & plotting
pip install -e .

# With DICOM RTSTRUCT / RTDOSE support
pip install -e ".[dicom]"

# With lint and test tools
pip install -e ".[dev]"
```

---

## Quickstart

### 1. Run the Zero-PHI Synthetic 3-Center Breast Radiotherapy Demo

```bash
radiobio-eval demo --output-dir outputs/demo_breast_radiobio
```

### 2. Run Multi-Center Cohort Statistics on Any Evaluated Plan CSV

```bash
radiobio-eval cohort-stats \
  --input-csv outputs/demo_breast_radiobio/synthetic_breast_cohort.csv \
  --output-dir outputs/cohort_summary
```

*(Pass `--birth-year --reference-year 2025` if your CSV stores birth years in the `Age` column.)*

### 3. Python API Example

```python
import numpy as np
from radiobio_plan_eval import compute_bed, compute_ntcp_lkb, compute_tcp_empirical

doses = np.linspace(46.0, 52.0, 25)
vols = np.ones_like(doses)

print("BED (50 Gy / 25 fx, a/b=4):", compute_bed(50.0, 2.0, 4.0))
print("Empirical TCP:", compute_tcp_empirical(doses, vols, 25, 4.0, 30.89, 1.3))
print("LKB NTCP (Lung):", compute_ntcp_lkb(np.linspace(1, 30, 25), vols, 25, 3.0, 24.5, 0.35, 0.87))
```

---

## Verification & Benchmarks

```bash
pytest
python benchmarks/benchmark_radiobio_models.py
```

> **Clinical Disclaimer:** All radiobiological indices (BED, EQD2, gEUD, TCP, NTCP) are theoretical model estimates for research and educational use only — not for clinical treatment decision-making.

*(Original 2025 scripts remain preserved unaltered on Git branch `backup/original-pre-vmpri-2026-12-17`.)*

---

## License

Released under the [MIT License](LICENSE).

<!-- canonical-academic-profile-start -->
---

### Author & Canonical Academic Reference

Radiobiological plan evaluation toolkit developed by **Thanh-Tai Duong, Ph.D.** · [Interactive BED & EQD2 Calculator](https://thanhtaiduong.com/bed-eqd2/) · [Interactive Medical Physics Labs](https://thanhtaiduong.com/innovation/).

- **Author:** Thanh-Tai Duong, Ph.D. (Thanh Tai Duong · TS. Dương Thanh Tài)
- **Official Website:** [https://thanhtaiduong.com/](https://thanhtaiduong.com/)
- **Publications:** [https://thanhtaiduong.com/publications/](https://thanhtaiduong.com/publications/)
- **ORCID:** [0000-0001-7276-8105](https://orcid.org/0000-0001-7276-8105) · **Google Scholar:** [Profile](https://scholar.google.com/citations?hl=en&user=D_fwrx4AAAAJ) · **Semantic Scholar:** [2189581273](https://www.semanticscholar.org/author/Thanh-Tai-Duong/2189581273) · **OpenAlex:** [A5063326025](https://openalex.org/authors/A5063326025) · **Web of Science:** [U-9445-2018](https://www.webofscience.com/wos/author/record/U-9445-2018)
<!-- canonical-academic-profile-end -->
