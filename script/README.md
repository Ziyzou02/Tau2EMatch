# Calculation sources

This directory contains the calculation stages and execution tools for the manuscript. Commands below run from the Tau2EMatch root, which contains `script/`, `crosscheck/` and `numer_out/`.

## Directory index

| Directory | Contents |
|---|---|
| [common/](common) | Matching constants, evanescent prescription and process helpers |
| [one_loop_tau_edm/](one_loop_tau_edm) | One-loop current, form factor, source conversion and renormalization checks |
| [three_loop_tau_edm/](three_loop_tau_edm/README.md) | Local tau-dipole transfer and E2 projection |
| [four_loop_sp_edm/](four_loop_sp_edm) | I13/I22 kernels and integration, BMHV subtractions, matching assembly and evanescent coefficients |
| [tau_pair_phenomenology/](tau_pair_phenomenology/README.md) | Electron/tau constraints, the timelike form factor and the manuscript figure |

## Execution tools

| Entry | Function |
|---|---|
| [reproduce.py](reproduce.py), [reproduction.json](reproduction.json) | Stage selection, dependency order, input/output checks and calculation commands |
| [run_coefficients.py](run_coefficients.py) | Auxiliary bare-coordinate c2, c3, c1 leading and c1 NLO calculation |
| [four_loop_sp_edm/run_all.wl](four_loop_sp_edm/run_all.wl) | Four-loop stage selector; `FOURLOOP_STAGE` accepts `prepare`, `symbolic`, `assemble` or `all`, with `assemble` as the default |
| [four_loop_sp_edm/bmhv/run_static.ps1](four_loop_sp_edm/bmhv/run_static.ps1) | Windows launcher for the assembly stage |
| [four_loop_sp_edm/specialfunction/matching.jl](four_loop_sp_edm/specialfunction/matching.jl) | Numerical matching from the I13/I22 endpoint results |
| [tau_pair_phenomenology/phenomenology.py](tau_pair_phenomenology/phenomenology.py) | Constraint calculation, independent Phi integration check and figure generation |

```text
python -B script/reproduce.py --plan
python -B script/reproduce.py --run all
python -B script/run_coefficients.py --stage all --workers 2
python -B script/tau_pair_phenomenology/phenomenology.py
```

`--run all` includes the coefficient calculation; `run_coefficients.py` also provides a separate coefficient entry. `--run STAGE` uses the prerequisite outputs for that stage, and `--with-dependencies` executes its dependencies. The stage recipe runs each calculation in a separate process and checks its declared outputs.

## Environments and data

Python dependencies are in [requirements.txt](requirements.txt). Julia environments are specified by the [three-loop project](three_loop_tau_edm/Project.toml) and [four-loop project](four_loop_sp_edm/Project.toml).

The coefficient workflow uses Python and a Wolfram command-line kernel with FeynCalc and the externally obtained [LiteRed2/RNL sources](three_loop_tau_edm/vendor/README.md). It supports Windows; `BMHV_PYTHON` and `BMHV_WOLFRAM` select the executables. Its `BMHV_OUTPUT_ROOT` setting selects the output directory. The mixed Wolfram/Julia matching pipeline uses `numer_out/` under that calculation root.

The [numer_out index](../numer_out/README.md) identifies fixed inputs and output locations. The [root README](../README.md) describes environment settings and stage commands.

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
| `coefficients` | Auxiliary bare-coordinate c2/c3/c1 leading/NLO equations and their mixing/projection ingredients |

The manuscript uses renormalized finite subtractions `[E_i]_R=[E_i]_MSbar-b_i[O_eD]_MSbar`. The auxiliary `c_i` calculated by the `coefficients` stage instead parameterize a bare-coordinate transformation `T=1+epsilon C`; they are not the manuscript's `b_i`. See the [coefficient conventions](four_loop_sp_edm/bmhv/evanescent_coefficients/README.md) and [scheme comparison scope](../crosscheck/coverage.md).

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

The I13 precision, peak and mapped checks share an implementation with separate wrappers. `endpoint22.jl` supports single integrations and batch refinement; `endpoint22_batch.jl` calls its batch mode. The recipe specifies the output filenames. The [phenomenology index](tau_pair_phenomenology/README.md) describes the figure inputs and numerical checks.
