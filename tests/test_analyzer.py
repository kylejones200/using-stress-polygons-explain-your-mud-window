from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from stress_mud_window.analyzer import (
    calculate_hydrostatic_pressure,
    calculate_vertical_stress,
    default_sample_csv,
    pressure_to_mud_weight,
    run_demo,
)


def test_constant_density_vertical_stress():
    depth = np.array([0.0, 1000.0])
    rhob = np.array([2.5, 2.5])
    df = calculate_vertical_stress(depth, rhob, overburden_gradient_kpa_m=0.0)
    assert df["sv_mpa"].iloc[-1] == pytest.approx(24.516625, rel=1e-4)


def test_seeds_overburden_above_first_sample():
    depth = np.array([2600.0, 2601.0])
    rhob = np.array([2.45, 2.45])
    df = calculate_vertical_stress(depth, rhob, overburden_gradient_kpa_m=23.0)
    assert df["sv_mpa"].iloc[0] == pytest.approx(59.8, rel=1e-4)


def test_hydrostatic_at_1000m():
    assert calculate_hydrostatic_pressure(1000.0, 1.03) == pytest.approx(10.10084845, rel=1e-4)


def test_pressure_to_mud_weight_roundtrip_10ppg():
    depth_m = 3048.0  # 10,000 ft
    rho_gcc = 10.0 / 8.345404
    pressure_mpa = rho_gcc * 1000.0 * 9.80665 * depth_m / 1e6
    assert pressure_to_mud_weight(pressure_mpa, depth_m) == pytest.approx(10.0, rel=1e-5)


def test_sample_csv_exists_and_runs(tmp_path: Path):
    sample = default_sample_csv()
    assert sample.exists()
    df = pd.read_csv(sample)
    assert {"DEPTH", "RHOB"}.issubset(df.columns)
    assert df["DEPTH"].min() == pytest.approx(2600.0)
    assert df["DEPTH"].max() == pytest.approx(3350.0)
    results = run_demo(sample, tmp_path)
    assert len(results) > 1000
    assert (tmp_path / "stability_results.csv").exists()
    assert (tmp_path / "stability_analysis.png").exists()
    near = results.iloc[(results["depth_m"] - 2800).abs().argmin()]
    assert near["sv_mpa"] == pytest.approx(62.0, abs=5.0)
    assert near["mud_min_ppg"] < near["mud_max_ppg"]
    assert near["window_ppg"] > 0.5
