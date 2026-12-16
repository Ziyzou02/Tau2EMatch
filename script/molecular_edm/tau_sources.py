"""Constrain d_tau(m_tau) and C_SP(m_tau) from the two molecular measurements.

Combine manuscript Eqs. (3.5) and (3.8), with d_e(m_tau)=0
and no independent electron-nucleon CP-odd source. Nuclear equivalent C_S
coefficients are evaluated separately for Th and Hf. No loop calculation is run.
"""

# Imports

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

from joint_fit import DE_UNIT, DELTA_CHI2, INPUTS, ROOT, draw

sys.path.insert(0, str(ROOT / "script"))
from tau_pair_phenomenology import phenomenology as tau_pair


# Configuration

INPUT = tau_pair.load_inputs()
HBARC = tau_pair.HBARC
GF = 1.1663787e-5  # GeV^-2, CODATA 2022
ALPHA = INPUT.alpha
MASS_E = INPUT.mass_electron
MASS_TAU = INPUT.mass_tau
SOURCE_UNITS = np.array([1e-16, 0.1])  # Internal fit normalization: e cm, GeV^-2.
PLOT_UNITS = np.array([1e-17, 1e-3])  # Display axes: e cm, GeV^-2.
NUCLEI = (
    {"name": "Th", "Z": 90, "A": 232, "kappa": 0.66},
    {"name": "Hf", "Z": 72, "A": 180, "kappa": 0.76},
)


# Matching and fit

def response():
    a3, bsp = INPUT.a3, INPUT.bsp
    charge = math.sqrt(4 * math.pi * ALPHA)
    k = MASS_TAU / (8 * math.pi**2)
    transfer = MASS_E / MASS_TAU * (ALPHA / math.pi)**3
    # d_e in e cm from inputs (d_tau in e cm, C_SP in GeV^-2).
    electron = transfer * np.array([a3, HBARC * k * bsp])
    # d_tau/e in natural units equals its numerical value in e cm / HBARC.
    gamma4 = -charge**4 / (96 * math.pi**2 * MASS_TAU**3) * np.array([1 / HBARC, k])
    cs_rows = []
    nuclear_inputs = []
    for nucleus in NUCLEI:
        radius_fm = 1.27 * nucleus["A"]**(1 / 3)
        radius = radius_fm * 1e-13 / HBARC  # GeV^-1
        factor = (-math.sqrt(2) / GF * nucleus["kappa"] * 24 * nucleus["Z"]**2
                  * ALPHA**2 / (math.pi * nucleus["A"]) * MASS_E / radius
                  * math.log(MASS_TAU / MASS_E))
        cs = factor * gamma4
        eta = (math.sqrt(2) / GF * nucleus["kappa"] * 4 * nucleus["Z"]**2
               * ALPHA**4 / (math.pi * nucleus["A"]) * MASS_E
               / (MASS_TAU**3 * radius) * math.log(MASS_TAU / MASS_E))
        if not np.allclose(cs, eta * np.array([1 / HBARC, k]), rtol=2e-14, atol=0):
            raise ArithmeticError("The direct and factorized four-photon conversions disagree.")
        cs_rows.append(cs)
        nuclear_inputs.append({**nucleus, "radius_fm": radius_fm, "eta_GeV": eta})
    cs_response = np.array(cs_rows)
    molecular_r = np.array([row["r"] for row in INPUTS])
    molecular = electron[None, :] + molecular_r[:, None] * cs_response
    details = {
        "matching": {"A3": a3, "BSP": bsp, "alpha": ALPHA, "mass_e_GeV": MASS_E,
                     "mass_tau_GeV": MASS_TAU, "GF_GeV_minus2": GF, "hbar_c_GeV_cm": HBARC},
        "nuclei": nuclear_inputs,
        "electron_response": electron.tolist(),
        "gamma4_response": gamma4.tolist(),
        "cs_response": cs_response.tolist(),
        "molecular_response": molecular.tolist(),
    }
    return molecular * SOURCE_UNITS / DE_UNIT, details


def fit():
    design, details = response()
    observed = np.array([row["observed"] / DE_UNIT for row in INPUTS])
    sigma = np.array([math.hypot(row["stat"], row["syst"]) / DE_UNIT for row in INPUTS])
    weighted = design / sigma[:, None]
    best = np.linalg.lstsq(weighted, observed / sigma, rcond=None)[0]
    _, singular, right = np.linalg.svd(weighted, full_matrices=False)
    factor = right.T / singular
    covariance = factor @ factor.T
    chi2_min = float(np.sum(((design @ best - observed) / sigma)**2))
    angle = np.linspace(0, 2 * math.pi, 2401)
    contour = best[:, None] + math.sqrt(DELTA_CHI2) * factor @ np.vstack((np.cos(angle), np.sin(angle)))
    delta = np.sum(((design @ contour - observed[:, None]) / sigma[:, None])**2, axis=0) - chi2_min
    boundary_error = float(np.max(np.abs(delta - DELTA_CHI2)))
    if boundary_error > 1e-8:
        raise ArithmeticError("Source contour fails the original molecular likelihood.")
    # For two measurements and two sources this independent inverse is exact.
    inverse_best = np.linalg.solve(design, observed)
    if not np.allclose(best, inverse_best, rtol=1e-10, atol=1e-12):
        raise ArithmeticError("SVD fit and direct molecular inversion disagree.")
    halfwidth = np.sqrt(DELTA_CHI2 * np.diag(covariance))
    projections = np.column_stack((best - halfwidth, best + halfwidth)) * SOURCE_UNITS[:, None]
    prediction = design @ best * DE_UNIT
    best_physical = best * SOURCE_UNITS
    summary = {
        "assumptions": "d_e(m_tau)=0; no independent semileptonic source; fixed matching/nuclear/molecular inputs; independent Gaussian errors.",
        "experimental_inputs": list(INPUTS),
        **details,
        "source_order": ["d_tau(m_tau) [e cm]", "C_SP(m_tau) [GeV^-2]"],
        "fit_parameter_units": SOURCE_UNITS.tolist(),
        "source_axis_units": PLOT_UNITS.tolist(),
        "observable_unit_e_cm": DE_UNIT,
        "scaled_design": design.tolist(),
        "best_fit": best_physical.tolist(),
        "covariance": (covariance * np.outer(SOURCE_UNITS, SOURCE_UNITS)).tolist(),
        "correlation": float(covariance[0, 1] / math.sqrt(covariance[0, 0] * covariance[1, 1])),
        "joint_95_axis_projections": projections.tolist(),
        "joint_delta_chi2": DELTA_CHI2,
        "chi2_min": chi2_min,
        "predicted_D_at_best_fit_e_cm": prediction.tolist(),
        "predicted_de_at_best_fit_e_cm": float(np.array(details["electron_response"]) @ best_physical),
        "predicted_Cs_at_best_fit": (np.array(details["cs_response"]) @ best_physical).tolist(),
        "weighted_design_condition": float(singular[0] / singular[-1]),
        "contour_max_delta_chi2_error": boundary_error,
    }
    return best, contour, design, observed, sigma, summary


# Figure and exports

def collider_contours():
    """Use the manuscript's inputs and two-parameter Gaussian tau contours."""
    inputs = INPUT
    tau_pair.check_form_factor(inputs)
    angle = np.linspace(0, 2 * math.pi, 2401)
    circle = np.vstack((np.cos(angle), np.sin(angle)))
    styles = (
        {"label": "Belle", "color": "#3d5f99", "exclude": True},
        {"label": r"Belle II ($10\,\mathrm{ab}^{-1}$)", "color": "#007852", "dashes": (3.5, 2)},
        {"label": r"STCF ($10\,\mathrm{ab}^{-1}$)", "color": "#7d38a8", "dashes": (4, 1.5, 0.9, 1.5)},
    )
    contours, report = [], []
    for constraint, style in zip((tau_pair.BELLE, *tau_pair.PROJECTIONS), styles):
        mean = np.array([constraint.mean_real, constraint.mean_imag])
        sigma = np.array([constraint.sigma_real, constraint.sigma_imag])
        measured = mean[:, None] + math.sqrt(DELTA_CHI2) * sigma[:, None] * circle
        form_factor = tau_pair.phi(constraint.energy, inputs.mass_tau)
        csp = -measured[1] / (tau_pair.HBARC * inputs.k * form_factor.imag)
        dipole = measured[0] + tau_pair.HBARC * inputs.k * form_factor.real * csp
        xy = np.array([dipole / PLOT_UNITS[0], csp / PLOT_UNITS[1]])
        # Check the transformed boundary in the original Re/Im likelihood.
        prediction = tau_pair.tau_edm(dipole / tau_pair.HBARC, tau_pair.signed_root(csp),
                                      constraint.energy, inputs)
        residual = np.vstack((prediction.real, prediction.imag)) - mean[:, None]
        error = float(np.max(np.abs(np.sum((residual / sigma[:, None])**2, axis=0) - DELTA_CHI2)))
        if error > 1e-10:
            raise ArithmeticError("Collider contour fails the Re/Im likelihood.")
        contours.append({**style, "contour": xy})
        report.append({"name": constraint.name, "energy_GeV": constraint.energy,
                       "mean_Re_Im_e_cm": mean.tolist(), "sigma_Re_Im_e_cm": sigma.tolist(),
                       "joint_delta_chi2": DELTA_CHI2, "boundary_error": error})
    return contours, report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "figs/edm_joint_constraints_linear.pdf")
    parser.add_argument("--preview", type=Path, default=ROOT / "figs/edm_joint_constraints_linear.png")
    parser.add_argument("--results", type=Path, default=ROOT / "numer_out/molecular_edm/tau_source_results.json")
    args = parser.parse_args()
    best, contour, design, observed, sigma, summary = fit()
    comparisons, summary["collider_comparison"] = collider_contours()
    display_scale = SOURCE_UNITS / PLOT_UNITS
    draw(args.output, args.preview, best * display_scale,
         contour * display_scale[:, None], design / display_scale, observed, sigma,
         xlim=(-3, 3), ylim=(-3, 9.5),
         xlabel=r"$d_\tau(m_\tau)\ [10^{-17}\,e\,\mathrm{cm}]$",
         ylabel=r"$C_{SP}(m_\tau)\ [10^{-3}\,\mathrm{GeV}^{-2}]$",
         origin_label=None,
         title="Electron and collider constraints on tau CP-odd sources",
         manuscript_ticks=True, band_linewidth=0.05, joint_linewidth=0.05,
         shade_excluded=True, show_joint=False,
         measurement_labels=("Electron EDM, ThO (ACME 2018)", r"Electron EDM, HfF$^{+}$ (2023)"),
         extra_contours=comparisons)
    args.results.parent.mkdir(parents=True, exist_ok=True)
    with args.results.open("w", encoding="utf-8", newline="\r\n") as handle:
        handle.write(json.dumps(summary, indent=2) + "\n")
    print("Best fit [e cm, GeV^-2]:", summary["best_fit"])
    print("Projections of joint 95% region:", summary["joint_95_axis_projections"])
    print("Correlation:", summary["correlation"])
    print("Molecular response in axis units:", summary["scaled_design"])
    print("Contour residual:", summary["contour_max_delta_chi2_error"])
    print("Figure:", args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
