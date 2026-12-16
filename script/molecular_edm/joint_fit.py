"""Fit d_e and C_S to the ThO/HfF+ inputs in Appendix C.

Use independent Gaussian experimental errors and fixed molecular coefficients.
The joint 95% contour has two degrees of freedom; each experimental band has
one measured combination. Run from any directory with numpy and matplotlib.
"""

# Imports

from __future__ import annotations

import argparse
import json
import math
import os
from pathlib import Path
from statistics import NormalDist
import tempfile

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "tau2e-matplotlib"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, PathPatch
from matplotlib.path import Path as PlotPath
from matplotlib.ticker import AutoMinorLocator
import numpy as np


# Configuration

ROOT = Path(__file__).resolve().parents[2]
DE_UNIT = 1e-29  # e cm
CS_UNIT = 1e-9
CONFIDENCE = 0.95
DELTA_CHI2 = -2 * math.log1p(-CONFIDENCE)  # Exact chi-square quantile for 2 dof.
Z95 = NormalDist().inv_cdf((1 + CONFIDENCE) / 2)
INPUTS = (
    {"name": "ThO", "year": 2018, "observed": 4.3e-30,
     "stat": 3.1e-30, "syst": 2.6e-30, "r": 1.5e-20,
     "source": "https://doi.org/10.1038/s41586-018-0599-8"},
    {"name": "HfF+", "year": 2023, "observed": -1.3e-30,
     "stat": 2.0e-30, "syst": 0.6e-30, "r": 0.92e-20,
     "source": "https://doi.org/10.1126/science.adg4084"},
)


# Calculation

def fit():
    """Solve the weighted linear fit in displayed axis units."""
    design = np.array([[1.0, row["r"] * CS_UNIT / DE_UNIT] for row in INPUTS])
    observed = np.array([row["observed"] / DE_UNIT for row in INPUTS])
    sigma = np.array([math.hypot(row["stat"], row["syst"]) / DE_UNIT for row in INPUTS])
    weighted_design = design / sigma[:, None]
    precision = weighted_design.T @ weighted_design
    covariance = np.linalg.inv(precision)
    best = np.linalg.solve(precision, weighted_design.T @ (observed / sigma))
    chi2_min = float(np.sum(((design @ best - observed) / sigma)**2))
    angle = np.linspace(0, 2 * math.pi, 1441)
    circle = np.vstack((np.cos(angle), np.sin(angle)))
    contour = best[:, None] + math.sqrt(DELTA_CHI2) * np.linalg.cholesky(covariance) @ circle

    # Evaluate the plotted contour with the experimental likelihood itself.
    contour_delta = np.sum(((design @ contour - observed[:, None]) / sigma[:, None])**2, axis=0) - chi2_min
    boundary_error = float(np.max(np.abs(contour_delta - DELTA_CHI2)))
    if boundary_error > 1e-9:
        raise ArithmeticError("The plotted boundary does not reproduce the joint likelihood.")

    units = np.array([DE_UNIT, CS_UNIT])
    summary = {
        "inputs": list(INPUTS),
        "assumptions": "Independent Gaussian errors; stat/syst added in quadrature; fixed r_X; universal C_S.",
        "sigma_e_cm": (sigma * DE_UNIT).tolist(),
        "parameter_order": ["d_e [e cm]", "C_S"],
        "axis_units": units.tolist(),
        "best_fit": (best * units).tolist(),
        "covariance": (covariance * np.outer(units, units)).tolist(),
        "correlation": float(covariance[0, 1] / math.sqrt(covariance[0, 0] * covariance[1, 1])),
        "chi2_min": chi2_min,
        "chi2_at_origin": float(np.sum((observed / sigma)**2)),
        "joint_confidence": CONFIDENCE,
        "joint_degrees_of_freedom": 2,
        "joint_delta_chi2": DELTA_CHI2,
        "individual_band_z": Z95,
        "contour_max_delta_chi2_error": boundary_error,
    }
    return best, contour, design, observed, sigma, summary


# Figure and exports

def shade_outside(ax, contour, xlim, ylim, color, alpha, *, hatch=None):
    """Fill the plotting window outside a closed confidence contour."""
    window = PlotPath([(xlim[0], ylim[0]), (xlim[1], ylim[0]),
                       (xlim[1], ylim[1]), (xlim[0], ylim[1]),
                       (xlim[0], ylim[0])], closed=True)
    vertices = np.asarray(contour).T
    area = np.sum(vertices[:, 0] * np.roll(vertices[:, 1], -1)
                  - vertices[:, 1] * np.roll(vertices[:, 0], -1))
    # Opposite winding leaves the confidence region unfilled.
    hole = PlotPath(vertices[::-1] if area > 0 else vertices, closed=True)
    ax.add_patch(PathPatch(PlotPath.make_compound_path(window, hole),
                           facecolor=matplotlib.colors.to_rgba(color, alpha),
                           edgecolor="#b9c7df" if hatch else color,
                           hatch=hatch, linewidth=0, zorder=1))


def draw(output, preview, best, contour, design, observed, sigma, *,
         xlim=(-3.5, 1.5), ylim=(-1.4, 3.4),
         xlabel=r"$d_e\ [10^{-29}\,e\,\mathrm{cm}]$", ylabel=r"$C_S\ [10^{-9}]$",
         origin_label=r"$(d_e,C_S)=(0,0)$",
         title="Joint 95% CL region for electron EDM and C_S", manuscript_ticks=False,
         band_linewidth=0.9, joint_linewidth=2.0, shade_excluded=False,
         show_joint=True, measurement_labels=None, extra_contours=()):
    plt.rcParams.update({
        "font.family": "serif", "font.serif": ["STIXGeneral"],
        "mathtext.fontset": "stix", "font.size": 12,
        "axes.labelsize": 15, "axes.linewidth": 0.8,
        "xtick.direction": "in", "ytick.direction": "in",
        "xtick.top": True, "ytick.right": True,
        "hatch.linewidth": 0.3,
        "pdf.fonttype": 42, "savefig.facecolor": "white",
    })
    fig, ax = plt.subplots(figsize=(7.0, 5.5), layout="constrained")
    x = np.linspace(*xlim, 1200)
    colors = ("#648fbd", "#cf963c")
    labels = measurement_labels or (r"ThO (ACME 2018), 95%", r"HfF$^{+}$ (2023), 95%")
    handles = []
    for index, (color, label) in enumerate(zip(colors, labels)):
        center = (observed[index] - design[index, 0] * x) / design[index, 1]
        half_width = Z95 * sigma[index] / design[index, 1]
        if shade_excluded:
            lower = np.clip(center - half_width, *ylim)
            upper = np.clip(center + half_width, *ylim)
            ax.fill_between(x, ylim[0], lower, color=color, alpha=0.12, linewidth=0, zorder=1)
            ax.fill_between(x, upper, ylim[1], color=color, alpha=0.12, linewidth=0, zorder=1)
        else:
            ax.fill_between(x, center - half_width, center + half_width,
                            color=color, alpha=0.20, linewidth=0, zorder=1)
        ax.plot(x, center - half_width, color=color, lw=band_linewidth, alpha=0.8, zorder=2)
        ax.plot(x, center + half_width, color=color, lw=band_linewidth, alpha=0.8, zorder=2)
        handles.append(Patch(facecolor=color, alpha=0.35, label=label))
    joint_color = "#b7a6d6"
    if show_joint:
        if shade_excluded:
            shade_outside(ax, contour, xlim, ylim, joint_color, 0.20)
        else:
            ax.fill(contour[0], contour[1], color=joint_color, alpha=0.25, linewidth=0, zorder=3)
        ax.plot(contour[0], contour[1], color=joint_color, lw=joint_linewidth, zorder=4)
    best_visible = (show_joint and xlim[0] <= best[0] <= xlim[1]
                    and ylim[0] <= best[1] <= ylim[1])
    if best_visible:
        ax.plot(*best, marker="*", color=joint_color, ms=12, markeredgecolor="white",
                markeredgewidth=0.6, linestyle="none", zorder=6)
    if origin_label is not None:
        ax.plot(0, 0, marker="o", ms=5.5, markerfacecolor="white",
                markeredgecolor="#333333", linestyle="none", zorder=6)
    if show_joint:
        handles.append(Patch(facecolor=joint_color, edgecolor=joint_color, alpha=0.65,
                             linewidth=min(joint_linewidth, 1.0),
                             label=(r"Joint 95% CL ($\Delta\chi^2>5.991$)" if shade_excluded
                                    else r"Joint 95% CL ($\Delta\chi^2=5.991$)")))
    if best_visible:
        handles.append(Line2D([], [], color=joint_color, marker="*", ms=10,
                              linestyle="none", label="Best fit"))
    if origin_label is not None:
        handles.append(Line2D([], [], color="#333333", marker="o", markerfacecolor="white",
                              ms=5, linestyle="none", label=origin_label))
    for extra in extra_contours:
        color, label, xy = extra["color"], extra["label"], extra["contour"]
        if extra.get("exclude", False):
            shade_outside(ax, xy, xlim, ylim, color, 0.08, hatch="\\\\")
            ax.plot(*xy, color=color, lw=0.9, zorder=4)
            handles.append(Patch(facecolor=matplotlib.colors.to_rgba(color, 0.08),
                                 edgecolor="#b9c7df", hatch="\\\\", linewidth=0.5, label=label))
        else:
            line, = ax.plot(*xy, color=color, lw=1.0, dashes=extra["dashes"],
                            label=label, zorder=4)
            handles.append(line)
    ax.set(xlim=xlim, ylim=ylim, xlabel=xlabel, ylabel=ylabel)
    ax.axhline(0, color="#888888", lw=0.65, linestyle=":", zorder=0)
    ax.axvline(0, color="#888888", lw=0.65, linestyle=":", zorder=0)
    if manuscript_ticks:
        # Tick positions and subdivisions of manuscript Fig. 3.
        xticks, yticks = [-2, -1, 0, 1, 2], [-2, 0, 2, 4, 6, 8]
        ax.set_xticks(xticks, [f"${value:g}$" for value in xticks])
        ax.set_yticks(yticks, [f"${value:g}$" for value in yticks])
        ax.tick_params(which="major", length=3.5, width=0.6, labelsize=9)
        ax.tick_params(which="minor", length=2.0, width=0.4)
    ax.xaxis.set_minor_locator(AutoMinorLocator(5 if manuscript_ticks else 2))
    ax.yaxis.set_minor_locator(AutoMinorLocator(5 if manuscript_ticks else 2))
    ax.grid(color="#e5e7eb", linewidth=0.5, zorder=0)
    ax.set_axisbelow(True)
    ax.legend(handles=handles, loc="upper right", frameon=True, framealpha=0.96,
              edgecolor="#dddddd", fontsize=10.5, handlelength=1.5, borderpad=0.8)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, metadata={"Title": title,
                                  "Creator": "Tau2E molecular_edm/joint_fit.py"})
    if preview is not None:
        preview.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(preview, dpi=220)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "figs/de_cs_joint_95cl.pdf")
    parser.add_argument("--preview", type=Path, default=ROOT / "figs/de_cs_joint_95cl.png")
    parser.add_argument("--results", type=Path, default=ROOT / "numer_out/molecular_edm/fit_results.json")
    args = parser.parse_args()
    best, contour, design, observed, sigma, summary = fit()
    draw(args.output, args.preview, best, contour, design, observed, sigma)
    args.results.parent.mkdir(parents=True, exist_ok=True)
    with args.results.open("w", encoding="utf-8", newline="\r\n") as handle:
        handle.write(json.dumps(summary, indent=2, ensure_ascii=True) + "\n")
    print(f"Best fit: d_e = {summary['best_fit'][0]:.8g} e cm, C_S = {summary['best_fit'][1]:.8g}")
    print(f"Joint 95% threshold: {DELTA_CHI2:.9f}; boundary error: {summary['contour_max_delta_chi2_error']:.3g}")
    print(f"Figure: {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
