# Tau2EMatch

Source code for reproducing the results of *Four-loop electron EDM matching and timelike tau electric dipole form factor* ([arXiv:2610.28400](https://arxiv.org/abs/2610.28400)).

Install the [required dependencies](docs/DEPENDENCIES.md), including the separately obtained [LiteRed2 sources](script/three_loop_tau_edm/vendor/README.md). Run from the project root:

```text
python -B script/reproduce.py --plan
python -B script/reproduce.py --run all
```

See the [calculation guide](script/README.md), [independent checks](crosscheck/README.md), and [figure instructions](script/molecular_edm/README.md) for details.

[group_review/](group_review/README.md) provides a convenient way to review and check the results by organizing related calculations and results into different classes.

The main recipe includes the E1 finite-term audit and the E2 and E3 static
projections in Section 3 and Appendix A. To repeat only the latter two, run
`python -B script/reproduce.py --run projections`. The [FIRE checks](crosscheck/coverage.md)
include a separate three-loop E1 calculation. The production recipe uses shared
algebra modules from `crosscheck/src/`. FIRE6 and the Linux pySecDec workflow
are separate, optional checks. See [software references](docs/DEPENDENCIES.md#external-software-references)
and [the checks of Ward identities and scale dependence](script/README.md#checks-of-the-physical-result).

## Four-photon matching and molecular EDMs

The revised analysis has separate entry points. From the repository root, run
the [four-photon matching](script/four_photon_matching/README.md) with a Wolfram
console kernel, then the [independent momentum-space check](crosscheck/four_photon_momentum/README.md).
Each command starts a fresh kernel.

```text
math -noinit -noprompt -script script/four_photon_matching/run_all.wl
math -noinit -noprompt -script crosscheck/four_photon_momentum/src/validate_integrals.wl
math -noinit -noprompt -script crosscheck/four_photon_momentum/src/calculate.wl
math -noinit -noprompt -script crosscheck/four_photon_momentum/src/compare.wl
```

The [molecular fits](script/molecular_edm/README.md) use Python, NumPy,
Matplotlib and mpmath. They use the analytic matching formulas and the
distributed constants, so they can run independently of the kernel stages.

```text
python -B script/molecular_edm/joint_fit.py
python -B script/molecular_edm/tau_sources.py
```

These commands reproduce the universal electron fit (Fig. 6) and the revised
tau-source constraints (Fig. 3). The [reference results](reference/README.md)
include the symbolic coefficients, comparison reports and fit data.
The [figure manifest](figs/manifest.json) maps all seven manuscript figures to their sources. See the [diagram instructions](docs/DEPENDENCIES.md#additional-calculations-and-diagrams) for the vector files.
LiteRed2 is required for the full multiloop pipeline. The commands above
run without it.
