# Checks of the calculation results

This directory provides diagram generation, BMHV Dirac algebra, FIRE reduction, master-integral evaluation and coefficient checks for the results in [script/](../script/README.md). [Coverage](coverage.md) identifies the production result associated with each check and the limits of the comparison. [Conventions](conventions.md) specifies signs, normalizations and subtraction schemes.

The four-loop calculation uses a FIRE/master-integral route separate from the parameter-integral route in `script/`. The production E2, c3 and c1 calculations import algebra and counterterm-forest engines from this directory, so those callers are not separate implementations. FeynCalc comparisons, gauge variation and distinct master-integral evaluations supply additional checks.

## Directory index

| Path | Contents |
|---|---|
| [run.py](run.py) | Stage selection, source/dependency checks and subprocess execution |
| [src/](src) | Diagram generation, shared algebra modules, FIRE interfaces, master integrals and four-loop assembly |
| [c1_g0_4/](c1_g0_4/README.md) | E1 three-loop projection, two-loop mixing and gauge checks |
| [secdec/](secdec) | pySecDec generators and integration driver |
| [secdec/runs.toml](secdec/runs.toml) | Generator arguments and integration settings for CAL, J19, J19it, KITEd3 and TOP |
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

FeynCalc must be available to the selected Wolfram kernel. These external tools are dependencies of the calculation.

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
| `dirac` | Python Dirac algebra against FeynCalc |
| `three-loop` | Local-dipole transfer, F3 reduction and assembly |
| `e2` | E2 diagram generation, reduction and projection |
| `zmd` | On-shell mass/dipole and renormalization checks |
| `c1` | E1 three-loop projection, two-loop mixing and c1 assembly |
| `c1-gauge` | Two-loop renormalization constants with `FL2_XI=0` |
| `secdec` | Generation, compilation and integration of the configured masters |
| `masters` | Master values, Gegenbauer integration and IBP comparisons |
| `four-loop` | Four-loop diagrams, source counterterms, reductions and MS0 assembly |

`--stage all` uses this order. `masters` consumes `secdec` results; numerical four-loop assembly consumes master values. Individual stages require their inputs to exist. Leading c1/c3 ingredient scripts are also available in `src/` and `c1_g0_4/src/`; the complete coefficient entry is [run_coefficients.py](../script/run_coefficients.py), as described in [coverage](coverage.md).

## Inputs and outputs

Runtime files belong to `results/`, `ibp/`, `cache/` and `logs/`, with the same directories under `c1_g0_4/` for coefficient calculations. pySecDec builds belong to `secdec/NAME/`, with numerical records such as `secdec/J19_result.json`. Generated outputs are not required distribution files.

The four-loop target collector processes 72 `four13.py` outputs, 48 `four22.py` outputs and 20 CT2 outputs. F4a uses the 178 auxiliary targets alongside generated diagram targets. `prepare_f4b_images.wl` maps the F4b masters to F4a targets. `combine4.wl` reads F4a tags `r3,r5`, F3 tag `r3` and F4b tag `r1`.

`gegen_kite.py` writes `results/gegen_F1.json` for the KITE fit. The `zmd` stage passes captured on-shell output to `zmd_post.wl` through a temporary file. Diagram-set checks read `completed_*.json` and detect missing, duplicate or extra diagrams. Some evaluators print Laurent coefficients and residuals for inspection; a successful process exit alone is not a mathematical acceptance criterion.
