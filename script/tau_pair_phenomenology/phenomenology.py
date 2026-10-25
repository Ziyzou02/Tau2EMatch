"""Calculate uncorrelated joint 95% tau constraints and draw the manuscript figure.

Use real local sources at mu=M, d_e^DG=0 and no independent electron-nucleon
CP-odd source. EDM intervals are in e cm; x=d_tau(M)/e and
y=sign(C_SP)*sqrt(abs(C_SP)) are in GeV^-1. No loop matching is repeated.

Run from any directory with Python 3.12+, numpy, matplotlib, mpmath and LaTeX.
The displayed axes use the manuscript units: 1e-17 e cm and 1e-3 GeV^-2.
The only mathematical input is script/common/matching_constants.toml.
"""

# Imports

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
import json
import math
import os
from pathlib import Path
import sys
import tomllib


# Configuration

ROOT = Path(__file__).resolve().parents[2]
sys.dont_write_bytecode = True

import numpy as np
import mpmath as mp

HBARC = 1.973269804e-14  # GeV cm; d/e in GeV^-1 -> d in e cm.
XLIM = (-3e-17 / HBARC, 3e-17 / HBARC)
YLIM = (-0.11, 0.11)
CLIM = (-0.004, 0.010)  # Displayed linear C_SP bounds, GeV^-2.
JOINT_CONFIDENCE = 0.95
JOINT_CHI2 = -2 * math.log(0.05)  # Exact 95% quantile for two degrees of freedom.
SOURCES = {
    "electron": "https://arxiv.org/html/2212.11841v3#S3.E4",
    "belle": "https://arxiv.org/html/2108.11543v3#S7.E18",
    "projections": "https://arxiv.org/html/2510.23348v3#S3.T1",
}


@dataclass(frozen=True)
class Inputs:
    mass_tau: float
    mass_electron: float
    alpha: float
    a3: float
    bsp: float
    bsp_error: float
    electron_limit: float = 4.1e-30

    @property
    def k(self) -> float:
        return self.mass_tau / (8 * math.pi**2)

    @property
    def electron_factor(self) -> float:
        return HBARC * self.mass_electron / self.mass_tau * (self.alpha / math.pi)**3


@dataclass(frozen=True)
class TauConstraint:
    name: str
    energy: float
    mean_real: float
    mean_imag: float
    sigma_real: float
    sigma_imag: float
    label: str
    color: str
    dash: tuple[int, ...] = ()

    def __post_init__(self):
        values = (self.energy, self.mean_real, self.mean_imag, self.sigma_real, self.sigma_imag)
        if not all(math.isfinite(value) for value in values) or min(self.sigma_real, self.sigma_imag) <= 0:
            raise ValueError("Tau constraints require finite inputs and positive standard deviations")


# Belle central values and total one-sigma uncertainties, in e cm.
# Correlation is assumed zero; this reconstructs an approximate joint contour.
BELLE = TauConstraint(
    "belle", 10.58, -0.62e-17, -0.40e-17, 0.63e-17, 0.32e-17,
    r"Belle joint 95% C.L. $(\sqrt{s}=10.58\,\mathrm{GeV})$", "#4d6e9d",
)
PROJECTIONS = (
    TauConstraint(
        "belle_ii", 10.58, 0.0, 0.0, 6.6e-19, 1.2e-19,
        r"Belle II $(10\,\mathrm{ab}^{-1},\ 10.58\,\mathrm{GeV})$",
        "#007852", (9, 5),
    ),
    TauConstraint(
        "stcf", 6.3, 0.0, 0.0, 2.8e-18, 7e-19,
        r"STCF $(6.3\,\mathrm{GeV})$", "#7d38a8", (10, 4, 2, 4),
    ),
)


# Functions

def load_inputs() -> Inputs:
    with (ROOT / "script/common/matching_constants.toml").open("rb") as handle:
        matching = tomllib.load(handle)
    exact = [int(value) for value in matching["A3_coefficients"]]
    a3 = exact[0] / exact[1] + exact[2] / exact[3] * float(matching["zeta3"])
    a3 += exact[4] / exact[5] * math.pi**4
    return Inputs(1.77693, 0.00051099895069, 1 / 137.035999177, a3,
                  float(matching["BSP"]), float(matching["BSP_absolute_error"]))


def phi(energy: float, mass: float) -> complex:
    """Upper-rim Phi, including a stable expansion near s=0."""
    if energy < 0 or mass <= 0:
        raise ValueError("Energy must be nonnegative and mass positive")
    z = (energy / mass)**2
    if z == 0:
        return 0j
    if z < 0.1:
        term = total = z / 6
        for n in range(1, 40):
            term *= z * n / (2 * (2 * n + 3))
            total += term
            if abs(term) <= math.ulp(total):
                break
        return complex(total)
    if z < 4:
        t = math.sqrt(4 / z - 1)
        return complex(2 - 2 * t * math.atan(1 / t))
    if z == 4:
        return 2 + 0j
    beta = math.sqrt(1 - 4 / z)
    return complex(2 - beta * (2 * math.log1p(beta) - math.log(4 / z)), math.pi * beta)


def signed_root(value):
    return np.sign(value) * np.sqrt(np.abs(value))


def coefficient(y):
    return np.asarray(y) * np.abs(y)


def electron_edm(x, y, inputs: Inputs):
    return inputs.electron_factor * (inputs.a3 * np.asarray(x) + inputs.k * inputs.bsp * coefficient(y))


def tau_edm(x, y, energy: float, inputs: Inputs):
    return HBARC * (np.asarray(x) - inputs.k * coefficient(y) * phi(energy, inputs.mass_tau))


def electron_edges(y, inputs: Inputs):
    center = -inputs.k * inputs.bsp / inputs.a3 * coefficient(y)
    halfwidth = inputs.electron_limit / (inputs.electron_factor * inputs.a3)
    return center - halfwidth, center + halfwidth, center


def tau_chi2(prediction, constraint: TauConstraint):
    """Two-parameter quadratic form with diagonal Re/Im covariance."""
    prediction = np.asarray(prediction)
    return ((prediction.real - constraint.mean_real) / constraint.sigma_real)**2 + \
           ((prediction.imag - constraint.mean_imag) / constraint.sigma_imag)**2


def tau_y_limits(constraint: TauConstraint, inputs: Inputs):
    """Projection of the joint ellipse onto signed sqrt(C_SP), not a marginal CI."""
    slope = -HBARC * inputs.k * phi(constraint.energy, inputs.mass_tau).imag
    if slope == 0:
        raise ValueError("A bounded tau contour requires a nonzero absorptive part")
    radius = math.sqrt(JOINT_CHI2) * constraint.sigma_imag
    return np.sort(signed_root(np.asarray([constraint.mean_imag - radius,
                                          constraint.mean_imag + radius]) / slope))


def tau_contour(constraint: TauConstraint, inputs: Inputs):
    """Map the Gaussian Re/Im ellipse into the two real source coefficients.

    The returned y is signed sqrt(C_SP), preserving the numerical-table units.
    The figure displays C_SP itself, where this linear inverse map is an ellipse.
    """
    ph = phi(constraint.energy, inputs.mass_tau)
    if ph.imag == 0:
        raise ValueError("A bounded tau contour requires a nonzero absorptive part")
    theta = np.linspace(0, 2 * np.pi, 2001)
    radius = math.sqrt(JOINT_CHI2)
    real = constraint.mean_real + radius * constraint.sigma_real * np.cos(theta)
    imag = constraint.mean_imag + radius * constraint.sigma_imag * np.sin(theta)
    csp = -imag / (HBARC * inputs.k * ph.imag)
    x = real / HBARC + inputs.k * ph.real * csp
    return x, signed_root(csp)


def cancellation_ratio(energy: float, inputs: Inputs, bsp: float | None = None) -> complex:
    """d_tau(s)/(e C_SP) on the electron-cancellation direction, in GeV."""
    matching = inputs.bsp if bsp is None else bsp
    return -inputs.k * (matching / inputs.a3 + phi(energy, inputs.mass_tau))


def real_zero(inputs: Inputs) -> float:
    lower, upper = 2 * inputs.mass_tau, 20.0
    if not cancellation_ratio(lower, inputs).real < 0 < cancellation_ratio(upper, inputs).real:
        raise ValueError("The cancellation zero is not bracketed")
    for _ in range(70):
        middle = (lower + upper) / 2
        if cancellation_ratio(middle, inputs).real < 0:
            lower = middle
        else:
            upper = middle
    return (lower + upper) / 2


def phi_integral(energy: float, mass: float) -> complex:
    """Independent parameter integral; its cut has the upper-rim +i pi sign."""
    with mp.workdps(40):
        z = (mp.mpf(str(energy)) / mp.mpf(str(mass)))**2
        if energy == 2 * mass:
            return 2 + 0j
        if z > 4:
            beta = mp.sqrt(1 - 4 / z)
            first, second = (1 - beta) / 2, (1 + beta) / 2
            integrand = lambda x: -mp.log(z) - mp.log(abs(x - first)) - mp.log(abs(x - second))
            real = mp.quad(integrand, [0, first, second, 1])
            return complex(real, mp.pi * beta)
        return complex(mp.quad(lambda x: -mp.log(1 - z * x * (1 - x)), [0, 1]))


def analyze(inputs: Inputs) -> dict:
    """Calculate phenomenology and reject inconsistent boundaries before drawing."""
    y = np.linspace(*YLIM, 1601)
    lower, upper, center = electron_edges(y, inputs)
    residual = max(float(np.max(np.abs(np.abs(electron_edm(edge, y, inputs)) / inputs.electron_limit - 1)))
                   for edge in (lower, upper))
    if residual > 1e-10 or np.max(np.abs(electron_edm(center, y, inputs))) > inputs.electron_limit * 1e-10:
        raise ArithmeticError("Electron boundaries fail their defining inequality")
    energies = (0.0, 0.01, 1.0, 3.0, 2 * inputs.mass_tau, 4.0, 6.3, 10.58, 20.0)
    phi_residual = max(abs(phi(e, inputs.mass_tau) - phi_integral(e, inputs.mass_tau)) for e in energies)
    if phi_residual > 1e-11:
        raise ArithmeticError("Phi disagrees with its defining parameter integral")
    constraints = {}
    for constraint in (BELLE, *PROJECTIONS):
        x, y = tau_contour(constraint, inputs)
        prediction = tau_edm(x, y, constraint.energy, inputs)
        chi2 = tau_chi2(prediction, constraint)
        boundary_residual = float(np.max(np.abs(chi2 - JOINT_CHI2)))
        if boundary_residual > 1e-10:
            raise ArithmeticError(f"{constraint.name} contour fails its joint chi-square boundary")
        mean = constraint.mean_real + 1j * constraint.mean_imag
        inside = tau_chi2(mean + 0.99 * (prediction - mean), constraint)
        outside = tau_chi2(mean + 1.01 * (prediction - mean), constraint)
        if not (np.all(inside < JOINT_CHI2) and np.all(outside > JOINT_CHI2)):
            raise ArithmeticError(f"{constraint.name} interior/exterior classification failed")
        csp = coefficient(y)
        if min(x) < XLIM[0] or max(x) > XLIM[1] or min(csp) < CLIM[0] or max(csp) > CLIM[1]:
            raise ArithmeticError(f"{constraint.name} contour does not fit the figure")
        constraints[constraint.name] = {
            "energy_GeV": constraint.energy,
            "mean_real_ecm": constraint.mean_real, "mean_imag_ecm": constraint.mean_imag,
            "sigma_real_ecm": constraint.sigma_real, "sigma_imag_ecm": constraint.sigma_imag,
            "correlation_assumed": 0.0,
            "confidence_level": JOINT_CONFIDENCE, "degrees_of_freedom": 2,
            "delta_chi2": JOINT_CHI2,
            "CSP_joint_projection_GeVminus2": coefficient(tau_y_limits(constraint, inputs)).tolist(),
            "maximum_boundary_chi2_residual": boundary_residual,
            "InteriorExteriorClassification": True,
        }
    curve_energies = np.unique(np.r_[np.linspace(0, 20, 1801), 2 * inputs.mass_tau, 6.3, 10.58, real_zero(inputs)])
    curve = np.array([cancellation_ratio(float(energy), inputs) for energy in curve_energies])
    if not np.all(np.isfinite(curve)) or phi(0, inputs.mass_tau) != 0j or phi(3, inputs.mass_tau).imag != 0:
        raise ArithmeticError("The cancellation curve has an invalid static/threshold limit")
    band_halfwidth = inputs.electron_limit / (inputs.electron_factor * inputs.a3)
    matching_shift = inputs.k * inputs.bsp_error / inputs.a3 * max(abs(value) for value in coefficient(np.asarray(YLIM)))
    return {
        "A3": inputs.a3, "BSP": inputs.bsp, "BSP_absolute_error": inputs.bsp_error,
        "electron_band_halfwidth_GeVminus1": band_halfwidth,
        "maximum_BSP_boundary_shift_GeVminus1": matching_shift,
        "Phi_maximum_integral_residual": phi_residual,
        "electron_maximum_boundary_relative_residual": residual,
        "cancellation_real_zero_GeV": real_zero(inputs),
        "cancellation_ratio_at_Belle_GeV": [cancellation_ratio(10.58, inputs).real, cancellation_ratio(10.58, inputs).imag],
        "constraints": constraints, "sources": SOURCES,
        "interpretation": "Approximate joint 95% C.L. tau regions assuming uncorrelated Gaussian Re/Im uncertainties, with delta chi2 = 5.991464547107982 for two parameters. Belle is a reconstruction, not an official joint contour; projections are zero-centered. The electron band remains a separate 90% C.L. bound, not a combined 95% confidence region.",
        "curve": (curve_energies, curve),
    }


def draw(inputs: Inputs, output: Path, preview: Path | None) -> dict:
    """Draw the manuscript figure using the shared, independently checked contours."""
    cache = ROOT / "tmp/matplotlib"
    cache.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("MPLCONFIGDIR", str(cache))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    from matplotlib.legend_handler import HandlerPatch
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch, PathPatch, Rectangle
    from matplotlib.transforms import Affine2D
    from matplotlib.path import Path as MPath
    from matplotlib.ticker import AutoMinorLocator

    # Internal contour coordinates retain the original CSV/API convention.
    # Only display coordinates are converted to the manuscript's units.
    x_extent, y_extent = XLIM[1], YLIM[1]
    ys = np.linspace(-y_extent, y_extent, 1601)
    lower, upper, _ = electron_edges(ys, inputs)
    bx, by = tau_contour(BELLE, inputs)
    projections = {c.name: tau_contour(c, inputs) for c in PROJECTIONS}
    YS, XS = 1e3, HBARC / 1e-17
    ys, by = coefficient(ys) * YS, coefficient(by) * YS
    projections = {k: (x * XS, coefficient(y) * YS) for k, (x, y) in projections.items()}
    lower, upper, bx = lower * XS, upper * XS, bx * XS
    output.parent.mkdir(parents=True, exist_ok=True)
    RED, BLUE = '#b0413e', '#3d5f99'
    RED_HATCH, BLUE_HATCH = '#d4908e', '#8ea3cc'   # lighter hatch lines
    GREEN, PURPLE = '#007852', '#7d38a8'
    plt.rcParams.update({
        'text.usetex': True, 'font.family': 'serif', 'font.size': 9,
        'axes.labelsize': 10, 'xtick.labelsize': 9, 'ytick.labelsize': 9, 'legend.fontsize': 9,
        'axes.linewidth': .6, 'xtick.major.width': .6, 'ytick.major.width': .6,
        'xtick.minor.width': .4, 'ytick.minor.width': .4,
        'xtick.major.size': 3.5, 'ytick.major.size': 3.5, 'xtick.minor.size': 2, 'ytick.minor.size': 2,
        'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
        'lines.scale_dashes': False,
        'pdf.fonttype': 42, 'savefig.transparent': False,
    })
    W, H = 357, 302                            # pt; printed at width=0.70\linewidth = 357 pt
    left, right, bottom, top = 50, 6, 34, 5    # pt
    fig = plt.figure(figsize=(W / 72, H / 72))
    ax = fig.add_axes([left / W, bottom / H, (W - left - right) / W, (H - bottom - top) / H])
    ax.set_xlim(-x_extent * XS, x_extent * XS)
    ax.set_ylim(CLIM[0] * YS, CLIM[1] * YS)
    HATCH_STEP, HATCH_LW = 3.0, .3      # pt between hatch lines; drawn as plain clipped lines, not PDF patterns


    def hatch_segments(width, height, slope):
        step = HATCH_STEP * np.sqrt(2)
        return [[(c, 0), (c + slope * height, height)] for c in np.arange(-height, width + height, step)]


    def hatch(clip, slope, color):
        width, height = W - left - right, H - bottom - top
        box = Affine2D().scale(1 / width, 1 / height) + ax.transAxes
        lines = LineCollection(hatch_segments(width, height, slope), colors=color,
                               linewidths=HATCH_LW, transform=box, zorder=2)
        ax.add_collection(lines, autolim=False)
        lines.set_clip_path(clip)


    class HatchHandler(HandlerPatch):
        def __init__(self, slope):
            super().__init__()
            self.slope = slope

        def create_artists(self, legend, handle, xdescent, ydescent, width, height, fontsize, trans):
            rect = Rectangle((-xdescent, -ydescent), width, height, facecolor=handle.get_facecolor(),
                             edgecolor=handle.get_edgecolor(), lw=handle.get_linewidth(), transform=trans)
            lines = LineCollection([[(x - xdescent, y - ydescent) for x, y in seg]
                                    for seg in hatch_segments(width, height, self.slope)],
                                   colors=[handle.get_edgecolor()], linewidths=HATCH_LW, transform=trans)
            lines.set_clip_path(rect)
            return [rect, lines]


    pad = 1e-3
    x0, x1, y0, y1 = (-x_extent - pad) * XS, (x_extent + pad) * XS, (CLIM[0] - .01) * YS, (CLIM[1] + .01) * YS
    for xs in ((np.r_[x0, lower, x0], np.r_[y0, ys, y1]), (np.r_[x1, upper, x1], np.r_[y0, ys, y1])):
        region, = ax.fill(*xs, facecolor=RED, alpha=.10, lw=0, zorder=1)
        hatch(region, 1, RED_HATCH)
    outer = [(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)]
    inner = list(zip(bx, by))
    area = sum(xa * yb - xb * ya for (xa, ya), (xb, yb) in zip(inner[:-1], inner[1:]))
    inner = inner if area < 0 else inner[::-1]          # opposite orientation leaves a hole
    hole = MPath(outer + inner, [MPath.MOVETO] + [MPath.LINETO] * 3 + [MPath.CLOSEPOLY] +
                 [MPath.MOVETO] + [MPath.LINETO] * (len(inner) - 2) + [MPath.CLOSEPOLY])
    belle_region = ax.add_patch(PathPatch(hole, facecolor=BLUE, alpha=.10, lw=0, zorder=1))
    hatch(belle_region, -1, BLUE_HATCH)
    ax.plot(lower, ys, color=RED, lw=.8, zorder=3)
    ax.plot(upper, ys, color=RED, lw=.8, zorder=3)
    ax.plot(bx, by, color=BLUE, lw=.9, zorder=3)
    dashes = {'belle_ii': (GREEN, (3.5, 2)), 'stcf': (PURPLE, (4, 1.5, .9, 1.5))}
    for name, (color, dash) in dashes.items():
        ax.plot(*projections[name], color=color, lw=1, dashes=dash, zorder=4)

    xticks, yticks = [-2, -1, 0, 1, 2], [-2, 0, 2, 4, 6, 8]
    ax.set_xticks(xticks, ['$0$' if v == 0 else f'${v:g}$' for v in xticks])
    ax.set_yticks(yticks, ['$0$' if v == 0 else f'${v:g}$' for v in yticks])
    ax.xaxis.set_minor_locator(AutoMinorLocator(5))
    ax.yaxis.set_minor_locator(AutoMinorLocator(5))
    ax.set_xlabel(r'$d_\tau(m_\tau)\ \ [10^{-17}\,\mathrm{e\,cm}]$', labelpad=3)
    ax.set_ylabel(r'$C_{SP}(m_\tau)\ \ [10^{-3}\,\mathrm{GeV}^{-2}]$', labelpad=2)

    exclusion = [Patch(facecolor=(*matplotlib.colors.to_rgb(RED), .10), edgecolor=RED_HATCH, lw=.6,
                       label=r'Electron EDM'),
                 Patch(facecolor=(*matplotlib.colors.to_rgb(BLUE), .10), edgecolor=BLUE_HATCH, lw=.6,
                       label=r'Belle')]
    projection = [Line2D([], [], color=GREEN, lw=1, dashes=dashes['belle_ii'][1],
                         label=r'Belle II ($10\,\mathrm{ab}^{-1}$)'),
                  Line2D([], [], color=PURPLE, lw=1, dashes=dashes['stcf'][1],
                         label=r'STCF ($10\,\mathrm{ab}^{-1}$)')]
    legend = ax.legend(handles=exclusion + projection, loc='upper right', frameon=True, fancybox=False,
                       framealpha=1, edgecolor='0.6', borderpad=.35, handlelength=1.5, handleheight=.9,
                       handletextpad=.5, labelspacing=.25, borderaxespad=.3, handler_map={exclusion[0]: HatchHandler(1), exclusion[1]: HatchHandler(-1)})
    legend.get_frame().set_linewidth(.5)
    legend.set_zorder(5)

    fig.canvas.draw()
    box = legend.get_window_extent().transformed(ax.transData.inverted())
    inside = lambda x, y: (box.x0 <= x) & (x <= box.x1) & (box.y0 <= y) & (y <= box.y1)
    legend_clear = not any(np.any(inside(x, y)) for x, y in
                           [(lower, ys), (upper, ys), (bx, by), *projections.values()])
    if not legend_clear:
        raise ArithmeticError("Legend covers a contour")
    fig.savefig(output, metadata={'Title': 'Electron and tau EDM constraints in linear coordinates',
                                  'Subject': 'Electron and Belle exclusions; Belle II and STCF projections',
                                  'Creator': None, 'CreationDate': None})
    if preview is not None:
        preview.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(preview, dpi=600)
    plt.close(fig)
    pdf_bytes = output.read_bytes()
    vector_pdf = pdf_bytes.startswith(b'%PDF') and b'/Subtype /Image' not in pdf_bytes and b'/PatternType' not in pdf_bytes
    if not vector_pdf:
        raise ArithmeticError("Expected a vector PDF without raster images or pattern fills")

    return {
        "LegendDoesNotCoverContours": bool(legend_clear),
        "VectorPDFWithoutRasterOrPatterns": bool(vector_pdf),
        "axes": "d_tau(m_tau) [1e-17 e cm]; C_SP(m_tau) [1e-3 GeV^-2]",
        "width_pt": W, "height_pt": H,
        "xlim_1e17_ecm": [-x_extent * XS, x_extent * XS],
        "ylim_1e3_GeVminus2": [CLIM[0] * YS, CLIM[1] * YS],
    }


def export_data(directory: Path, inputs: Inputs, analysis: dict) -> None:
    """Optional numerical tables; the figure itself requires no stored tables."""
    directory.mkdir(parents=True, exist_ok=True)
    energies, curve = analysis["curve"]
    with (directory / "electron_cancellation_curve.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["sqrt_s_GeV", "real_GeV", "imag_GeV", "real_lower_GeV", "real_upper_GeV"])
        for energy, value in zip(energies, curve):
            writer.writerow([energy, value.real, value.imag,
                             cancellation_ratio(float(energy), inputs, inputs.bsp + inputs.bsp_error).real,
                             cancellation_ratio(float(energy), inputs, inputs.bsp - inputs.bsp_error).real])
    for constraint in (BELLE, *PROJECTIONS):
        with (directory / f"{constraint.name}_boundary.csv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["d_tau_M_over_e_GeVminus1", "signed_sqrt_CSP_GeVminus1"])
            writer.writerows(zip(*tau_contour(constraint, inputs)))


def relative_path(path: Path) -> str:
    """Project-relative paths; external CLI destinations use a labelled filename."""
    try:
        return path.resolve().relative_to(ROOT).as_posix()
    except ValueError:
        return "external-output/" + path.name


def main(argv: list[str] | None = None, *, default_preview: bool = False) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "figs/edm_joint_constraints_linear.pdf")
    parser.add_argument("--preview", type=Path,
                        default=ROOT / "figs/edm_joint_constraints_linear.png" if default_preview else None,
                        help="Optional PNG copy for visual review")
    parser.add_argument("--data-dir", type=Path, help="Optional cancellation and contour CSV tables")
    parser.add_argument("--check-dir", type=Path,
                        default=ROOT / "numer_out/tau_pair_phenomenology/linear_axes",
                        help="Location of the figure validation record")
    parser.add_argument("--check-only", action="store_true",
                        help="Validate contours and the independent Phi integral without writing files")
    args = parser.parse_args(argv)
    inputs = load_inputs()
    analysis = analyze(inputs)
    report = {key: value for key, value in analysis.items() if key != "curve"}
    report["checks"] = {
        "IndependentPhiIntegral": analysis["Phi_maximum_integral_residual"] < 1e-11,
        "ElectronBoundaryAtPublished90Limit": analysis["electron_maximum_boundary_relative_residual"] < 1e-10,
        "TauContoursAtJoint95Boundary": True,  # analyze raises on any failed boundary/classification check.
        "Joint95CoverageForTwoParameters": math.isclose(1 - math.exp(-JOINT_CHI2 / 2), JOINT_CONFIDENCE, abs_tol=1e-14),
    }
    report["all_passed"] = all(report["checks"].values())
    if args.check_only:
        print(json.dumps(report, indent=2))
        return 0
    drawing = draw(inputs, args.output, args.preview)
    report["checks"].update({key: drawing[key] for key in
                             ("LegendDoesNotCoverContours", "VectorPDFWithoutRasterOrPatterns")})
    report.update(scope="Leading-order phenomenology and manuscript figure; no loop matching rerun",
                  drawing=drawing, figure=relative_path(args.output),
                  all_passed=all(report["checks"].values()))
    args.check_dir.mkdir(parents=True, exist_ok=True)
    check_path = args.check_dir / "checks.json"
    check_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    if args.data_dir:
        export_data(args.data_dir, inputs, analysis)
    # Custom outputs are useful for QA and do not change the manuscript manifest.
    manifest_path = ROOT / "figs/manifest.json"
    if args.output.resolve() == (ROOT / "figs/edm_joint_constraints_linear.pdf").resolve() and manifest_path.exists():
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        entries = [item for item in manifest["figures"]
                   if item.get("pdf", "").replace("\\", "/") == relative_path(args.output)]
        if len(entries) != 1:
            raise ValueError("Expected exactly one manuscript linear-figure manifest entry")
        entries[0].pop("base_reference", None)
        entries[0].update(drawing_source=relative_path(Path(__file__)),
                          verification_record=relative_path(check_path),
                          coordinate_presentation=drawing["axes"],
                          typography="Printed-size Computer Modern text; statistical interpretation is in the manuscript caption.",
                          confidence_level=JOINT_CONFIDENCE, delta_chi2=JOINT_CHI2,
                          degrees_of_freedom=2, correlation_assumed=0.0,
                          interpretation="Approximate uncorrelated Gaussian joint tau contours; separate electron 90% C.L. band.")
        manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
