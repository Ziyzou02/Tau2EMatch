# Checks of the calculation results

This directory provides diagram generation, BMHV Dirac algebra, FIRE reduction, master-integral evaluation and coefficient checks for the results in [script/](../script/README.md). [Coverage](coverage.md) identifies the production result associated with each check and the limits of the comparison. [Conventions](conventions.md) specifies signs, normalizations and subtraction schemes.

The four-loop calculation uses FIRE and master integrals. The production E2 and E3 checks share the algebra engines in this directory. See [coverage](coverage.md) for the scope of each comparison.

## Directory index

| Path | Contents |
|---|---|
| [run.py](run.py) | Stage selection, source/dependency checks and subprocess execution |
| [src/](src) | Diagram generation, shared algebra modules, FIRE interfaces, master integrals and four-loop assembly |
| [secdec/](secdec) | pySecDec generators and integration driver |
| [secdec/runs.toml](secdec/runs.toml) | Generator arguments and integration settings for J19, J19it, KITEd3 and TOP |
| [inputs/fire_targets.json](inputs/fire_targets.json) | 178 auxiliary F4a reduction targets |
| [coverage.md](coverage.md), [conventions.md](conventions.md) | Result correspondence, check scope and mathematical conventions |

## Dependencies

Python 3.12 or newer uses [requirements.txt](../script/requirements.txt). Symbolic and reduction stages use WolframScript, a Wolfram kernel, FeynCalc and FIRE6. The pySecDec stages use pySecDec, make and a C++ compiler in a suitable Unix/Linux environment.

| Environment variable | Purpose |
|---|---|
| `CROSSCHECK_WOLFRAMSCRIPT` | WolframScript executable; default: `wolframscript` on PATH |
| `FIRE6_ROOT` | FIRE6 installation directory containing `FIRE6.m` |
| `FIRE6_BIN` | FIRE6 executable; default: `FIRE6_ROOT/bin/FIRE6`, or `FIRE6` on PATH |
| `CROSSCHECK_MAKE` | Build executable; default: `make` on PATH |

FeynCalc must be available to the selected Wolfram kernel. Install FIRE6 and pySecDec separately. See the [external software references](../docs/DEPENDENCIES.md#external-software-references).

## Running

Run from `crosscheck/`:

```text
python -B run.py --plan
python -B run.py --check
python -B run.py --stage all --jobs 2 --execute
```

`--plan` lists commands. `--check` checks Python syntax, entry files, shared modules and dependencies. `--execute` performs the selected calculations. `--stage NAME` selects one stage, and `--jobs` controls supported parallel work.

| Stage | Calculation |
|---|---|
| `three-loop` | Local-dipole transfer, F3 reduction and assembly |
| `e1` | E1 electron-current diagrams, F3 reduction and one-loop counterterm |
| `e2` | E2 diagram generation, reduction and projection |
| `zmd` | On-shell mass/dipole and renormalization checks |
| `secdec` | Generation, compilation and integration of the configured masters |
| `masters` | Master values, Gegenbauer integration and IBP comparisons |
| `four-loop` | Four-loop diagrams, source counterterms, reductions and MS0 assembly |

`--stage all` uses this order. The `masters` stage consumes `secdec` results. Numerical four-loop assembly consumes master values. Individual stages require their inputs to exist.

## What the comparisons test

J19 and J19it integrate the same KITE master with two sector decompositions. KITEd3 and TOP constrain its Laurent coefficients through FIRE6 reductions. [kite_fit.wl](src/kite_fit.wl) combines these four records and a finite Gegenbauer integral. The fitted coefficients enter the four-loop MS0 sum. Compare its poles and scale logarithms as described in [coverage](coverage.md). The finite term needs a scheme conversion for a direct comparison with the paper.

Three optional Wolfram checks can be run individually with `wolframscript -file src/NAME.wl`.

- [projector.wl](src/projector.wl) checks the on-shell electron EDM projector and dual-tensor conventions.
- [xpole_fc.wl](src/xpole_fc.wl) evaluates the one-loop source bubble UV pole and its BMHV decomposition.
- [kite_weights.wl](src/kite_weights.wl) reports how master coefficients enter the poles and finite part of the four-loop sum. It requires `results/combine4_symbolic.m` from the four-loop stage.

## Inputs and outputs

Runtime files belong to `results/`, `ibp/`, `cache/` and `logs/`. pySecDec builds belong to `secdec/NAME/`, with numerical records such as `secdec/J19_result.json`. Generated outputs are not required distribution files.

The four-loop target collector processes 72 `four13.py` outputs, 48 `four22.py` outputs and 20 CT2 outputs. F4a uses the 178 auxiliary targets alongside generated diagram targets. `prepare_f4b_images.wl` maps the F4b masters to F4a targets. `combine4.wl` reads F4a tags `r3,r5`, F3 tag `r3` and F4b tag `r1`.

`gegen_kite.py` writes `results/gegen_F1.json` for the KITE fit. The `zmd` stage passes captured on-shell output to `zmd_post.wl` through a temporary file. Some evaluators print Laurent coefficients and residuals for inspection; a successful process exit alone is not a mathematical acceptance criterion.

## Four-photon matching

Run the [independent momentum calculation](four_photon_momentum/README.md)
after the [constant-field calculation](../script/four_photon_matching/README.md).
Only the final comparison reads the constant-field coefficients. The
[reference table](../reference/crosscheck/four_photon_momentum/out/comparison.tsv)
lists nine symbolic differences.
