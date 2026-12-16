# Calculation sources

This directory contains the calculation stages and execution tools for the manuscript. Commands below run from the Tau2EMatch root, which contains `script/`, `crosscheck/` and `numer_out/`.

## Directory index

| Directory | Contents |
|---|---|
| [common/](common) | Numerical matching constants and portable file handling |
| [one_loop_tau_edm/](one_loop_tau_edm) | One-loop current, form factor, source conversion and renormalization checks |
| [three_loop_tau_edm/](three_loop_tau_edm/README.md) | Local tau-dipole transfer and E2 projection |
| [four_loop_sp_edm/](four_loop_sp_edm) | I13/I22 kernels, BMHV subtractions, matching and E3 projection |
| [tau_pair_phenomenology/](tau_pair_phenomenology/README.md) | Timelike form factor and collider inputs for Figure 3 |

## Execution tools

| Entry | Function |
|---|---|
| [reproduce.py](reproduce.py), [reproduction.json](reproduction.json) | Stage selection, dependency order, input/output checks and calculation commands |
| [four_loop_sp_edm/run_all.wl](four_loop_sp_edm/run_all.wl) | Four-loop stage selector; `FOURLOOP_STAGE` accepts `prepare`, `symbolic`, `assemble` or `all`, with `assemble` as the default |
| [four_loop_sp_edm/bmhv/run_static.ps1](four_loop_sp_edm/bmhv/run_static.ps1) | Windows launcher for the assembly stage |
| [four_loop_sp_edm/specialfunction/matching.jl](four_loop_sp_edm/specialfunction/matching.jl) | Numerical matching from the I13/I22 endpoint results |
| [tau_pair_phenomenology/phenomenology.py](tau_pair_phenomenology/phenomenology.py) | Timelike response and independent Phi integral check |

```text
python -B script/reproduce.py --plan
python -B script/reproduce.py --run all
python -B script/tau_pair_phenomenology/phenomenology.py
```

`--run all` includes the E1 audit and the E2/E3 projections. Use `--run STAGE --with-dependencies` to regenerate the prerequisite outputs for a stage.

## Environments and data

Python dependencies are in [requirements.txt](requirements.txt). Julia environments are specified by the [three-loop project](three_loop_tau_edm/Project.toml) and [four-loop project](four_loop_sp_edm/Project.toml).

Set `BMHV_PYTHON` and `BMHV_WOLFRAM` to select executables. The mixed Wolfram/Julia pipeline uses `numer_out/` under the calculation root. The E2 reduction uses the separately installed [LiteRed2/RNL sources](three_loop_tau_edm/vendor/README.md).

The [numer_out index](../numer_out/README.md) describes generated outputs. The [root README](../README.md) describes environment settings and stage commands.

## Stage map

The [recipe](reproduction.json) defines these stages and their dependency order:

| Stage | Purpose |
|---|---|
| `one-loop` | One-loop source and QED renormalization inputs |
| `three-loop` | Ordinary dipole transfer, reduction, finite quadrature |
| `four-loop-kernels` | I13/I22 kernels and source subloops |
| `bmhv-symbolic` | Trace, projector, subintegral, endpoint and forest chain |
| `endpoint13` | Refined I13 value and grid, map, cutoff and arithmetic checks |
| `endpoint22` | Refined I22 value, independent five-dimensional comparison and convergence checks |
| `assembly` | Static assembly and endpoint-based numerical matching |
| `projections` | Static E2 and E3 projections, including the three-hatted sector |

## Static electron-dipole projections

The manuscript fixes the finite subtractions by requiring the renormalized
static electron-dipole projections to vanish. The [E1 audit](four_loop_sp_edm/bmhv/evanescent_13_rg_audit.wl)
checks the finite coefficient `23/9 + 48 zeta(3)` during assembly.

```text
python -B script/reproduce.py --run projections
```

The [E2 calculation](three_loop_tau_edm/README.md) retains the positive powers
of epsilon needed in source-pole products. The [E3 generator](four_loop_sp_edm/bmhv/e3_projection.py)
enumerates eight photon and tensor configurations. Its [evaluator](four_loop_sp_edm/bmhv/e3_projection.wl)
checks their inventory, Ward projections and UV poles. In units of
`m_e e^3/(16 pi^2)^2` with the common scale factor stripped, the one-hatted
component is 24 and the three-hatted component vanishes. Results are in `numer_out/three_loop_tau_edm/e2_result.wl`
and `numer_out/four_loop_sp_edm/e3_projection/e3_result.wl`.
The assembly uses its own sector results. See [coverage](../crosscheck/coverage.md).

## Matching inputs and precision

The matching coefficient is defined by

\[
B_{SP}=I_{13}+I_{22}-\frac{19775}{41472}
+\frac{\pi^4}{960}-\frac{11}{96}\zeta(3).
\]

`I13` and `I22` denote the finite, dimensionless internal-photon 1+3 and 2+2 integrals before the displayed dimensional-region and evanescent corrections. Loop momenta are measured in units of the tau pole mass; the leading electron-mass prefactor is outside these integrals. The matching formula is quoted at the tau-mass scale.

| Quantity | Definition and evaluation sources |
|---|---|
| `I13` | [Native parameter kernel](four_loop_sp_edm/finite13_tau_parametric.wl), [endpoint representation](four_loop_sp_edm/specialfunction/endpoint13.jl), [periodized quadrature](four_loop_sp_edm/specialfunction/periodized13.jl); [polynomial table description](../ancillary/I13_polynomials.md) |
| `I22` | [Finite kernel export](four_loop_sp_edm/finite22_export.wl), [endpoint quadrature](four_loop_sp_edm/specialfunction/endpoint22.jl), [refinement settings](four_loop_sp_edm/specialfunction/endpoint22_refinement.toml) |
| Exact matching coefficients | [Symbolic assembly](four_loop_sp_edm/bmhv/static_matching.wl), which exports `numer_out/four_loop_sp_edm/bmhv/static_matching_input.tsv` |
| Numerical `BSP` | [Finite assembly](four_loop_sp_edm/specialfunction/matching.jl), which reads the selected endpoint integrals and exact coefficients and writes `numer_out/four_loop_sp_edm/specialfunction/matching/result.toml` |
| Error propagation and displayed value | [Arithmetic audit](four_loop_sp_edm/specialfunction/matching_audit.py), [presentation constants](common/matching_constants.toml) |

The manuscript displays `BSP = 6.104`. The numerical presentation file specifies `6.104226` with an absolute allowance of `0.000021`. This allowance covers empirical quadrature convergence and rounding; it is neither a statistical confidence interval nor a rigorous integration bound, and excludes omitted perturbative and power corrections. The long central-value string and the 256-bit final arithmetic do not imply that the integrals are accurate to all stored digits. The assembly audit compares the calculated result and its propagated allowance with the presentation value. The figure reads the presentation file; running the figure alone does not reproduce the integrals.

The I13 audit compares endpoint maps, integration grids and arithmetic precision. The I22 audit compares the endpoint estimate to a direct five-dimensional Gauss integral at order 80. Both feed the matching uncertainty analysis. The [molecular fit guide](molecular_edm/README.md) describes the figure inputs and numerical checks.

## Checks of the physical result

The three-loop stage runs [Ward identities](three_loop_tau_edm/ward_checks.wl) and charge conjugation checks. After it finishes, [compare_literature.wl](three_loop_tau_edm/compare_literature.wl) compares the integrated transfer to the published analytic coefficient.

The symbolic stage checks the [soft photon Ward identity](four_loop_sp_edm/bmhv/dipole13_soft_ward.wl) and [renormalization group consistency](four_loop_sp_edm/bmhv/extended_rg_validation.wl). The separate [source logarithm calculation](four_loop_sp_edm/rg_logarithm.wl) tests scale cancellation between the induced dipole and the explicit logarithm using the one-loop, three-loop and four-loop inventory outputs. Run these optional comparisons in fresh kernels after the corresponding stages.

```text
math -noinit -noprompt -script script/three_loop_tau_edm/compare_literature.wl
math -noinit -noprompt -script script/four_loop_sp_edm/rg_logarithm.wl
```

## Additional calculations

- [Four-photon matching](four_photon_matching/README.md) derives the constant-field coefficient in Appendix D.
- [Molecular EDMs](molecular_edm/README.md) generates Figures 3 and 6 with the ThO and HfF+ inputs.

Run these separately from `reproduce.py --run all`, as described in the [project README](../README.md).
