# c1 coefficient checks

This directory calculates the E1 three-loop electron-dipole projection, two-loop mixing, local counterterm forests and gauge comparisons used to confirm the c1 result in [script/four_loop_sp_edm/bmhv/c1_nlo/](../../script/four_loop_sp_edm/bmhv/c1_nlo/README.md).

With `a0 = g0^2/(16 pi^2)`, the comparison target is

\[
c_1=-\frac{12}{155}a_0+
\frac{66960\zeta(3)+3836}{8835}a_0^2.
\]

The assembly computes the coefficient from its mixing inputs; the target is used only for comparison. The [conventions](../conventions.md) give the finite-basis factorization, coefficient equation and normalization.

## Directory index

| Path | Contents |
|---|---|
| [src/](src) | Diagram generators, FIRE interfaces, evaluators and assembly scripts |
| [../src/](../src) | Nine shared algebra modules |
| [../coverage.md](../coverage.md) | Production-result correspondence and limits of independence |

## Running

Run from the parent `crosscheck/` directory:

```text
python -B run.py --stage c1 --plan
python -B run.py --stage c1 --jobs 2 --execute
python -B run.py --stage c1-gauge --jobs 2 --execute
```

The `c1` stage uses `FL2_XI=1`; `c1-gauge` uses `FL2_XI=0`. The runner selects this directory as the working directory. Direct `src/*.py` calls also use this directory as their working directory. Scripts generate data in `results/`, reductions in `ibp/`, algebra caches in `cache/` and diagnostic output in `logs/`.

[assemble.wl](src/assemble.wl) writes `results/assemble.m`, including `c1_2`, `r1`, `Kterm` and the two-loop renormalization constants. [assemble_gauge.wl](src/assemble_gauge.wl) compares Landau-gauge constants with the Feynman-gauge expressions. [check_diagram_sets.py](src/check_diagram_sets.py) checks diagram coverage from completion JSON records or text logs and rejects missing, duplicate and extra diagrams.

The production coefficient scripts import the same mathematical engines. Their agreement is not a comparison between two independent diagram implementations. Gauge and FeynCalc comparisons, as well as FIRE and production LiteRed reductions, check distinct parts of the calculation. This directory's coefficient equations do not implement the full finite transformation of the four-loop source amplitude between MS0 and the manuscript prescription.
