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

`BMHV_PYTHON` and `BMHV_JULIA` select production interpreters. Run the combined recipe with the project-local `numer_out/` output directory.

## Inputs and outputs

[numer_out/](../numer_out/README.md) holds generated calculation results. The exact [I13 coefficient table](../ancillary/I13_polynomials.md) is retained for inspection; production scripts derive those polynomial expressions directly.

[reproduction.json](../script/reproduction.json) defines production stages, generated prerequisites and output locations. Missing generated intermediates require running their producing stages. Cross-check results, reduction files, logs, caches and compiled integration libraries are generated locally.

The four SVG diagrams under `figs/feynman_diagrams/` are included. PDF paths in the figure manifest are rendering destinations, not required inputs to the multiloop workflow.

## Additional calculations and diagrams

The four-photon calculation and momentum-space check require only a Wolfram console
kernel. The molecular plots use the Python packages in [requirements.txt](../script/requirements.txt)
and Matplotlib mathtext. The [four-photon diagram](../figs/feynman_diagrams/four_photon_matching.tex)
uses standalone, TikZ and the NewTX fonts. Run `pdflatex four_photon_matching.tex`
from `figs/feynman_diagrams/`.

Figures 1, 2, 4 and 5 use the SVG files in [the figure manifest](../figs/manifest.json).
The two Appendix A diagrams were recovered as vector outlines from the manuscript PDFs
with `pdftocairo -svg`. Their labels are paths. To export each diagram, run
the following in `figs/feynman_diagrams/` with Inkscape installed.

```text
inkscape one_loop_tau_leading.svg --export-area-page --export-filename=one_loop_tau_leading.pdf
inkscape four_loop_sp_source.svg --export-area-page --export-filename=four_loop_sp_source.pdf
inkscape counterterm_insertions.svg --export-area-page --export-filename=counterterm_insertions.pdf
inkscape evanescent_generation.svg --export-area-page --export-filename=evanescent_generation.pdf
```

## External software references

FIRE6, pySecDec, FORM and LiteRed are external software. The project supplies its own calculation scripts, integral indices and interfaces. Install external tools separately.

- A. V. Smirnov and F. S. Chukharev, [FIRE6, Feynman Integral REduction with modular arithmetic](https://doi.org/10.1016/j.cpc.2019.106877).
- S. Borowka and collaborators, [pySecDec](https://arxiv.org/abs/1703.09692).
- G. Heinrich and collaborators, [Numerical scattering amplitudes with pySecDec](https://arxiv.org/abs/2305.19768).
- J. Kuipers and collaborators, [FORM version 4.0](https://arxiv.org/abs/1203.6543).
- [LiteRed2/RNL version and upstream installation instructions](../script/three_loop_tau_edm/vendor/README.md).
