"""Throughput benchmark for self-contained EQD2, gEUD, Empirical TCP, and LKB NTCP evaluation."""

from __future__ import annotations

import json
import time

import numpy as np

from radiobio_plan_eval.models import compute_geud, compute_ntcp_lkb, compute_tcp_empirical


def run_benchmark(n_dvhs_list: tuple[int, ...] = (500, 2000, 10000)) -> list[dict[str, float | int]]:
    rng = np.random.default_rng(2026)
    bins = np.linspace(0.5, 55.0, 50)
    results: list[dict[str, float | int]] = []

    for n_dvhs in n_dvhs_list:
        vols = rng.uniform(0.1, 10.0, size=(n_dvhs, bins.size))

        t0 = time.perf_counter()
        for i in range(n_dvhs):
            _ = compute_geud(bins, vols[i], a=-7.2)
            _ = compute_tcp_empirical(bins, vols[i], n_fractions=25, alpha_beta_gy=4.0, d50_eqd2_gy=30.89, gamma50=1.3)
            _ = compute_ntcp_lkb(bins, vols[i], n_fractions=25, alpha_beta_gy=3.0, td50_eqd2_gy=24.5, m=0.35, n=0.87)
        elapsed_ms = (time.perf_counter() - t0) * 1000.0

        results.append(
            {
                "dvh_triplets_evaluated": n_dvhs,
                "elapsed_ms": round(elapsed_ms, 2),
                "dvhs_per_sec": round(n_dvhs / max(elapsed_ms / 1000.0, 1e-6), 0),
            }
        )
    return results


if __name__ == "__main__":
    print(json.dumps(run_benchmark(), indent=2))
