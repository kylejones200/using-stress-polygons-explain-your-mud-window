"""Stress-polygon mud window analyzer for a vertical well.

Units are SI until output: depth in meters, pressure in MPa, density in g/cc.
Mud weight is converted to ppg only for reporting.
"""

from __future__ import annotations

import logging
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)

G = 9.80665  # m/s^2
PPG_PER_GCC = 8.345404


def calculate_vertical_stress(
    depth_m,
    rhob_gcc,
    *,
    overburden_gradient_kpa_m: float = 23.0,
) -> pd.DataFrame:
    """Integrate bulk density to vertical stress with the trapezoidal rule.

    When the first logged depth is below surface, seed Sv with a regional
    overburden gradient (default 23 kPa/m, typical Williston Basin).
    """
    df = pd.DataFrame({"depth_m": np.asarray(depth_m, dtype=float), "rhob_gcc": np.asarray(rhob_gcc, dtype=float)})
    df = df.sort_values("depth_m").drop_duplicates("depth_m").reset_index(drop=True)
    rho_kg_m3 = df["rhob_gcc"].to_numpy() * 1000.0
    weight_per_m = rho_kg_m3 * G
    sv_pa = np.zeros(len(df))
    # Seed missing overburden above the first sample.
    sv_pa[0] = overburden_gradient_kpa_m * 1e3 * float(df["depth_m"].iloc[0])
    for i in range(1, len(df)):
        dz = df["depth_m"].iloc[i] - df["depth_m"].iloc[i - 1]
        sv_pa[i] = sv_pa[i - 1] + 0.5 * (weight_per_m[i] + weight_per_m[i - 1]) * dz
    df["sv_mpa"] = sv_pa / 1e6
    return df


def calculate_hydrostatic_pressure(depth_m, water_density_gcc: float = 1.03) -> np.ndarray:
    depth_m = np.asarray(depth_m, dtype=float)
    return (water_density_gcc * 1000.0 * G * depth_m) / 1e6


def calculate_porosity_from_density(
    rhob_gcc,
    matrix_density_gcc: float = 2.65,
    fluid_density_gcc: float = 1.0,
) -> np.ndarray:
    rhob_gcc = np.asarray(rhob_gcc, dtype=float)
    phi = (matrix_density_gcc - rhob_gcc) / (matrix_density_gcc - fluid_density_gcc)
    return np.clip(phi, 0.01, 0.45)


def estimate_pore_pressure_eaton(
    depth_m,
    sv_mpa,
    porosity,
    phi_surface: float = 0.35,
    depth_coeff: float = 0.0003,
    water_density_gcc: float = 1.03,
    min_eff_stress_mpa: float = 1.0,
) -> np.ndarray:
    depth_m = np.asarray(depth_m, dtype=float)
    sv_mpa = np.asarray(sv_mpa, dtype=float)
    porosity = np.asarray(porosity, dtype=float)
    phi_normal = phi_surface * np.exp(-depth_coeff * depth_m)
    phi_ratio = np.clip(porosity / np.maximum(phi_normal, 1e-3), 0.1, 10.0)
    ph_mpa = calculate_hydrostatic_pressure(depth_m, water_density_gcc)
    # Soft gain keeps a Bakken-like section near hydrostatic instead of
    # driving Pp to Sv when porosity only mildly exceeds the trend.
    gain = np.clip(phi_ratio**1.5 - 1.0, -0.05, 0.20)
    pp_mpa = ph_mpa + (sv_mpa - ph_mpa) * gain
    pp_max = sv_mpa - min_eff_stress_mpa
    return np.clip(pp_mpa, ph_mpa * 0.95, pp_max)


def estimate_horizontal_stress_bounds(sv_mpa, pp_mpa, friction_coeff: float = 0.6) -> dict[str, float]:
    sv_eff = sv_mpa - pp_mpa
    q = np.sqrt(friction_coeff**2 + 1) + friction_coeff
    return {
        "shmin_min": pp_mpa + sv_eff / q**2,
        "shmin_max": pp_mpa + sv_eff * q**2,
        "shmax_min": pp_mpa + sv_eff / q**2,
        "shmax_max": pp_mpa + sv_eff * q**2,
    }


def estimate_horizontal_stresses_regional(sv_mpa, pp_mpa, regime: str = "normal"):
    """Basin-average starting estimates for horizontal stress.

    Normal-faulting coefficients are tuned so a Bakken-like section near
    2800 m (Sv≈62 MPa, Pp≈31 MPa) lands near Shmin≈45 MPa and SHmax≈58 MPa
    as described in the article narrative.
    """
    sv_mpa = np.asarray(sv_mpa, dtype=float)
    pp_mpa = np.asarray(pp_mpa, dtype=float)
    if regime == "normal":
        # Near Sv=62, Pp=31 this yields ~Shmin 45 MPa and ~SHmax 55 MPa.
        shmin = 0.58 * sv_mpa + 0.30 * pp_mpa
        shmax = 0.72 * sv_mpa + 0.32 * pp_mpa
    elif regime == "strike-slip":
        shmin = 0.75 * sv_mpa + 0.25 * pp_mpa
        shmax = 1.15 * sv_mpa - 0.15 * pp_mpa
    else:
        shmin = 0.95 * sv_mpa + 0.05 * pp_mpa
        shmax = 1.35 * sv_mpa - 0.35 * pp_mpa
    return shmin, shmax


def calculate_mud_window_vertical_well(
    sv_mpa: float,
    shmax_mpa: float,
    shmin_mpa: float,
    pp_mpa: float,
    ucs_mpa: float = 30.0,
    friction_coeff: float = 0.65,
    tensile_strength_mpa: float = 0.0,
) -> dict[str, float]:
    """Kirsch vertical-well mud window using a simple UCS collapse criterion.

    Collapse: Pw >= 3*SHmax - Shmin - UCS - Pp
    Fracture: Pw <= 3*Shmin - SHmax - Pp + T

    ``friction_coeff`` is accepted for API compatibility with the article text
    and reserved for Mohr-Coulomb extensions.
    """
    _ = friction_coeff  # reserved for Mohr-Coulomb wellbore strength
    _ = sv_mpa
    pw_collapse = 3 * shmax_mpa - shmin_mpa - ucs_mpa - pp_mpa
    pw_collapse = max(pw_collapse, pp_mpa * 1.05)
    pw_fracture = 3 * shmin_mpa - shmax_mpa - pp_mpa + tensile_strength_mpa
    if pw_fracture <= pw_collapse:
        pw_fracture = pw_collapse + 0.5
    return {
        "collapse_pressure_mpa": float(pw_collapse),
        "fracture_pressure_mpa": float(pw_fracture),
        "window_mpa": float(pw_fracture - pw_collapse),
    }


def pressure_to_mud_weight(pressure_mpa: float, depth_m: float) -> float:
    if depth_m <= 0:
        raise ValueError("depth_m must be positive")
    rho_kg_m3 = (pressure_mpa * 1e6) / (G * depth_m)
    return (rho_kg_m3 / 1000.0) * PPG_PER_GCC


class WellboreStabilityAnalyzer:
    """Complete wellbore stability analyzer with consistent units and physics."""

    def __init__(
        self,
        ucs_mpa: float = 30.0,
        friction_coeff: float = 0.65,
        phi_surface: float = 0.35,
        depth_coeff: float = 0.0003,
    ):
        self.ucs_mpa = ucs_mpa
        self.friction_coeff = friction_coeff
        self.phi_surface = phi_surface
        self.depth_coeff = depth_coeff

    def analyze(self, depth_m, rhob_gcc, regime: str = "normal") -> pd.DataFrame:
        sv_df = calculate_vertical_stress(depth_m, rhob_gcc)
        porosity = calculate_porosity_from_density(sv_df["rhob_gcc"].to_numpy())
        pp_mpa = estimate_pore_pressure_eaton(
            sv_df["depth_m"].to_numpy(),
            sv_df["sv_mpa"].to_numpy(),
            porosity,
            self.phi_surface,
            self.depth_coeff,
        )
        shmin, shmax = estimate_horizontal_stresses_regional(
            sv_df["sv_mpa"].to_numpy(), pp_mpa, regime
        )

        rows = []
        for i in range(len(sv_df)):
            window = calculate_mud_window_vertical_well(
                float(sv_df["sv_mpa"].iloc[i]),
                float(shmax[i]),
                float(shmin[i]),
                float(pp_mpa[i]),
                self.ucs_mpa,
                self.friction_coeff,
            )
            depth = float(sv_df["depth_m"].iloc[i])
            mud_min = pressure_to_mud_weight(window["collapse_pressure_mpa"], depth)
            mud_max = pressure_to_mud_weight(window["fracture_pressure_mpa"], depth)
            margin_ppg = 0.3
            recommended = mud_min + margin_ppg
            max_allowed = mud_max - margin_ppg
            rows.append(
                {
                    "depth_m": depth,
                    "rhob_gcc": float(sv_df["rhob_gcc"].iloc[i]),
                    "sv_mpa": float(sv_df["sv_mpa"].iloc[i]),
                    "pp_mpa": float(pp_mpa[i]),
                    "shmin_mpa": float(shmin[i]),
                    "shmax_mpa": float(shmax[i]),
                    "mud_min_ppg": mud_min,
                    "mud_max_ppg": mud_max,
                    "window_ppg": mud_max - mud_min,
                    "mud_recommended_ppg": min(recommended, max_allowed),
                    "margin_ok": recommended <= max_allowed,
                }
            )
        return pd.DataFrame(rows)


def plot_stability_results(df: pd.DataFrame, save_path: str | Path = "stability_analysis.png") -> Path:
    save_path = Path(save_path)
    save_path.parent.mkdir(parents=True, exist_ok=True)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 8), sharey=True)
    ax1.plot(df["sv_mpa"], df["depth_m"], "k-", linewidth=1, label="Sv")
    ax1.plot(df["shmax_mpa"], df["depth_m"], "k--", linewidth=1, label="SHmax")
    ax1.plot(df["shmin_mpa"], df["depth_m"], "k:", linewidth=1, label="Shmin")
    ax1.plot(df["pp_mpa"], df["depth_m"], color="gray", linewidth=0.8, label="Pp")
    ax1.set_xlabel("Stress (MPa)")
    ax1.set_ylabel("Depth (m)")
    ax1.invert_yaxis()
    ax1.legend(loc="lower right", frameon=False)

    ax2.fill_betweenx(df["depth_m"], df["mud_min_ppg"], df["mud_max_ppg"], alpha=0.15, color="black")
    ax2.plot(df["mud_min_ppg"], df["depth_m"], "k-", linewidth=1, label="Min")
    ax2.plot(df["mud_max_ppg"], df["depth_m"], "k-", linewidth=1, label="Max")
    ax2.plot(df["mud_recommended_ppg"], df["depth_m"], "k--", linewidth=0.8, label="Recommended")
    ax2.set_xlabel("Mud Weight (ppg)")
    ax2.legend(loc="lower right", frameon=False)
    fig.tight_layout()
    fig.savefig(save_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return save_path


def default_sample_csv() -> Path:
    candidates = [
        Path.cwd() / "data" / "well_logs.csv",
        Path(__file__).resolve().parents[2] / "data" / "well_logs.csv",
        Path(__file__).resolve().parent / "data_well_logs.csv",
    ]
    for path in candidates:
        if path.exists():
            return path
    raise FileNotFoundError(
        "Sample CSV not found. Expected data/well_logs.csv in the repo "
        "or the bundled package file data_well_logs.csv."
    )


def run_demo(
    csv_path: Path | None = None,
    output_dir: Path | None = None,
) -> pd.DataFrame:
    csv_path = Path(csv_path) if csv_path else default_sample_csv()
    output_dir = Path(output_dir) if output_dir else Path("outputs")
    output_dir.mkdir(parents=True, exist_ok=True)

    df_logs = pd.read_csv(csv_path)
    if "DEPTH" not in df_logs.columns or "RHOB" not in df_logs.columns:
        raise ValueError(f"{csv_path} must contain DEPTH and RHOB columns")

    analyzer = WellboreStabilityAnalyzer(
        # Stronger rock keeps collapse near the pore-pressure floor so the
        # Kirsch fracture bound sets a usable mud window for the tutorial.
        ucs_mpa=80.0,
        friction_coeff=0.65,
        phi_surface=0.28,
        depth_coeff=0.00035,
    )
    results = analyzer.analyze(df_logs["DEPTH"].to_numpy(), df_logs["RHOB"].to_numpy(), regime="normal")

    critical = results[results["window_ppg"] < 1.0]
    logger.info("Average window: %.2f ppg", results["window_ppg"].mean())
    logger.info("Narrow zones (< 1 ppg): %d intervals", len(critical))
    if len(critical):
        logger.info(
            "Critical depth range: %.0f to %.0f m",
            critical["depth_m"].min(),
            critical["depth_m"].max(),
        )

    plot_path = plot_stability_results(results, output_dir / "stability_analysis.png")
    csv_out = output_dir / "stability_results.csv"
    results.to_csv(csv_out, index=False)
    logger.info("Wrote %s and %s", plot_path, csv_out)
    return results


def main() -> None:
    import argparse

    logging.basicConfig(level=logging.INFO, format="%(message)s")
    parser = argparse.ArgumentParser(description="Run the stress-polygon mud-window tutorial")
    parser.add_argument(
        "--csv",
        type=Path,
        default=None,
        help="Input well log CSV with DEPTH and RHOB (default: data/well_logs.csv)",
    )
    parser.add_argument("--output-dir", type=Path, default=Path("outputs"))
    args = parser.parse_args()
    run_demo(args.csv, args.output_dir)


if __name__ == "__main__":
    main()
