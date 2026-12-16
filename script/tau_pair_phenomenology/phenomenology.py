"""Timelike tau form factor, collider inputs and independent integral check for Figure 3."""

from __future__ import annotations

from dataclasses import dataclass
import math
from pathlib import Path
from statistics import NormalDist
import tomllib

import mpmath as mp
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
HBARC = 1.973269804e-14  # GeV cm


@dataclass(frozen=True)
class Inputs:
    mass_tau: float
    mass_electron: float
    alpha: float
    a3: float
    bsp: float
    bsp_error: float

    @property
    def k(self) -> float:
        return self.mass_tau / (8 * math.pi**2)


@dataclass(frozen=True)
class TauConstraint:
    name: str
    energy: float
    mean_real: float
    mean_imag: float
    sigma_real: float
    sigma_imag: float

    def __post_init__(self):
        values = (self.energy, self.mean_real, self.mean_imag, self.sigma_real, self.sigma_imag)
        if not all(math.isfinite(v) for v in values) or min(self.sigma_real, self.sigma_imag) <= 0:
            raise ValueError("Tau constraints require finite inputs and positive standard deviations")


# Reconstruct the marginal errors from Belle (arXiv:2108.11543, Eq. 18).
# Use the published intervals before rounding and assume zero Re/Im correlation.
_intervals = 1e-17 * np.array([[-1.85, 0.61], [-1.03, 0.23]])
_sigma = (_intervals[:, 1] - _intervals[:, 0]) / (2 * NormalDist().inv_cdf(0.975))
BELLE = TauConstraint("belle", 10.58, *_intervals.mean(axis=1), *_sigma)
# Projected one-sigma uncertainties in e cm, arXiv:2510.23348, Table I.
PROJECTIONS = (
    TauConstraint("belle_ii", 10.58, 0., 0., 6.6e-19, 1.2e-19),
    TauConstraint("stcf", 6.3, 0., 0., 2.8e-18, 7e-19),
)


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


def tau_edm(x, y, energy: float, inputs: Inputs):
    return HBARC * (np.asarray(x) - inputs.k * coefficient(y) * phi(energy, inputs.mass_tau))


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


def check_form_factor(inputs: Inputs) -> float:
    energies = (0.0, 0.01, 1.0, 3.0, 2 * inputs.mass_tau, 4.0, 6.3, 10.58, 20.0)
    phi_residual = max(abs(phi(e, inputs.mass_tau) - phi_integral(e, inputs.mass_tau)) for e in energies)
    if phi_residual > 1e-11:
        raise ArithmeticError("Phi disagrees with its defining parameter integral")
    return phi_residual


if __name__ == "__main__":
    inputs = load_inputs()
    print("Maximum absolute Phi residual:", check_form_factor(inputs))
    print("Real cancellation zero [GeV]:", real_zero(inputs))
