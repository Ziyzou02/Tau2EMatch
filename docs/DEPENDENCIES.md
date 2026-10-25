# Dependencies and execution paths

All relative commands and output paths refer to the Tau2EMatch root. The project does not require a surrounding paper directory or a separate ancillary archive.

## Python

Use Python 3.12 or newer with [requirements.txt](../script/requirements.txt). The pinned requirements are SymPy 1.14.0, mpmath 1.3.0, gmpy2 2.3.2, NumPy 2.5.4, Matplotlib 3.11.2 and SciPy 1.18.1. NumPy and SciPy set the Python minimum. Python dependencies vary by calculation stage.

pySecDec 1.6.5.post1 is a separate installation for the optional independent sector-decomposition route. It also needs make and a C++ compiler on a supported Unix/Linux build platform.

## Julia

The four-loop [Project.toml](../script/four_loop_sp_edm/Project.toml) declares Julia 1.13 compatibility and its manifest records Julia 1.13.1. The three-loop [manifest](../script/three_loop_tau_edm/Manifest.toml) records Julia 1.12.7 and its project uses QuadGK. Instantiate each supplied project environment separately.

## Wolfram packages

Production stages require a licensed Wolfram command-line kernel, FeynCalc, FeynHelpers and the Package-X backend used by FeynHelpers. The one-loop scripts call `PaXEvaluate`, `PaXEvaluateUV` and `PaXEvaluateIR` to evaluate scalar integrals; installing FeynCalc alone is insufficient.

Set `BMHV_WOLFRAM` to `WolframKernel`, `wolfram` or `math`, not `wolframscript`. Each production script runs in a fresh `-noinit` kernel. Install FeynCalc on the kernel's package search path and configure its package initialization to autoload the FeynHelpers add-on, with Package-X available to that add-on. Configuration only in a personal Wolfram initialization file is skipped by `-noinit`.

The supplied scripts use ``Needs["FeynCalc`"]``; they do not enable FeynHelpers themselves. The one-loop runtime stage requires `"FeynHelpers"` in ``FeynCalc`$LoadAddOns`` and a defined ``FeynCalc`PaXEvaluate``. This stage checks package loading; the subsequent integral evaluations also require a working Package-X installation. See [runtime_check.wl](../script/one_loop_tau_edm/runtime_check.wl) and [source_vertex.wl](../script/one_loop_tau_edm/source_vertex.wl) for the interfaces used.

[LiteRed2/RNL](../script/three_loop_tau_edm/vendor/README.md) is deliberately not redistributed. Obtain it directly from upstream under its applicable terms at the recorded commit. Its complete `Source/` tree belongs beneath `script/three_loop_tau_edm/vendor/rnlg-LiteRed2-f029531/`; the upstream source is excluded from this distribution.

## Independent reduction and plotting tools

Independent reductions use WolframScript and FIRE6. Set `FIRE6_ROOT` to an installation containing `FIRE6.m`, and `FIRE6_BIN` to its executable if necessary. `CROSSCHECK_WOLFRAMSCRIPT` and `CROSSCHECK_MAKE` override the corresponding executables.

Plot rendering requires a working LaTeX installation in addition to the Python plotting dependencies.

`BMHV_PYTHON` and `BMHV_JULIA` select production interpreters. The coefficient runner supports `BMHV_OUTPUT_ROOT`; the mixed Wolfram/Julia pipeline uses the local `numer_out/` tree and rejects an incompatible alternate output root.

## Inputs and outputs

The fixed tensor, degree table and numerical comparisons are listed in [numer_out/README.md](../numer_out/README.md). They are inputs to checks even though their directory also holds generated results. The exact [I13 coefficient table](../ancillary/I13_polynomials.md) is retained for inspection; production scripts derive those polynomial expressions directly.

[reproduction.json](../script/reproduction.json) defines production stages, generated prerequisites and output locations. Missing generated intermediates require running their producing stages. Cross-check results, reduction files, logs, caches and compiled integration libraries are generated locally.

The two SVG diagram masters under `figs/feynman_diagrams/` are included. PDF paths in the figure manifest are rendering destinations, not required inputs to the multiloop workflow.
