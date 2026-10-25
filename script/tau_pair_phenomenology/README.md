# Timelike form factor and constraints

[phenomenology.py](phenomenology.py) calculates the electron/tau constraint contours and writes a figure in the calculation directory. [linear_axes.py](linear_axes.py) calls the same implementation. Run from the Tau2EMatch root:

```text
python -B script/tau_pair_phenomenology/phenomenology.py --check-only
python -B script/tau_pair_phenomenology/phenomenology.py --preview figs/edm_joint_constraints_linear.png
```

## Inputs and outputs

The matching presentation input is [matching_constants.toml](../common/matching_constants.toml). The figure reads its BSP value and empirical numerical allowance; it does not execute the multi-loop calculation. The [calculation index](../README.md) gives the matching sources and output locations.

The default outputs are `figs/edm_joint_constraints_linear.pdf` and `numer_out/tau_pair_phenomenology/linear_axes/checks.json`, relative to the Tau2EMatch root. Figure generation updates the corresponding entry in [manifest.json](../../figs/manifest.json).

| Option | Output or action |
|---|---|
| `--check-only` | Prints the independent Phi integral and contour-boundary checks without writing files |
| `--output PATH` | Figure PDF destination |
| `--preview PATH` | Optional PNG preview |
| `--data-dir PATH` | Optional cancellation and contour CSV tables |
| `--check-dir PATH` | Directory for the figure check record |

Python dependencies are in [requirements.txt](../requirements.txt); setup commands are in the [root README](../../README.md).

## Calculation conventions

The real inputs are `d_tau(m_tau)` and `C_SP(m_tau)`, with the electron-dipole boundary `d_e(m_tau)=0` in the production prescription. The molecular-bound interpretation assumes no independent electron-nucleon CP-odd interaction. The timelike convention is `d_tau(s)=-e F3(s)`. The implementation checks Phi against a separate integral representation, including its absorptive part above the tau-pair threshold.

The calculation uses the contact-operator approximation. Its heavy-mediator interpretation requires small energy-to-mediator-mass ratios, including `s/m_phi^2`. A light propagating mediator requires a separate form factor and matching.

## Joint confidence contours

The tau contours assume independent Gaussian uncertainties for the real and imaginary EDM. With `rho = 0`, the allowed region satisfies

```text
((Re d - mean_Re) / sigma_Re)^2 + ((Im d - mean_Im) / sigma_Im)^2 <= 5.991464547107982
```

This threshold is the joint 95% quantile for two parameters, `-2 log(0.05)`. The inverse linear form-factor map gives ellipses in the displayed `d_tau(m_tau), C_SP(m_tau)` plane. The Belle ellipse is an approximate reconstruction under the zero-correlation assumption, not an official joint likelihood contour.

All EDM entries below are in `e cm`; uncertainties are one standard deviation.

| Constraint | sqrt(s), GeV | mean Re | mean Im | sigma Re | sigma Im |
|---|---:|---:|---:|---:|---:|
| Belle | 10.58 | -0.62e-17 | -0.40e-17 | 0.63e-17 | 0.32e-17 |
| Belle II projection | 10.58 | 0 | 0 | 6.6e-19 | 1.2e-19 |
| STCF projection | 6.3 | 0 | 0 | 2.8e-18 | 7.0e-19 |

The HfF+ electron-EDM limit remains a separate 90% C.L. bound. The white overlap is allowed by both constraints; it is not assigned a combined 95% confidence level. Input-source links and numerical checks are recorded in `checks.json`.

The figure retains the manuscript labels and axis ranges: `d_tau(m_tau)` from -3 to 3 in units of `1e-17 e cm`, and `C_SP(m_tau)` from -4 to 10 in units of `1e-3 GeV^-2`. State the statistical assumption in the caption:

> All tau contours assume uncorrelated Gaussian uncertainties in Re d_tau and Im d_tau, with Delta chi^2 = 5.99 for two parameters.

Optional boundary CSV files retain their existing internal coordinates: `x = d_tau(m_tau)/e` in `GeV^-1` and `y = sign(C_SP) sqrt(abs(C_SP))` in `GeV^-1`. The plotted coordinates are `HBARC*x / 1e-17` and `y*abs(y) / 1e-3`. Thus the CSV's second column is not the linear vertical coordinate displayed in the figure.

