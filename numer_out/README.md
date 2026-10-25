# Calculation inputs and outputs

This directory contains four fixed mathematical inputs and the constraint-figure check record. Calculation stages write expressions, kernels, reduction results and numerical records into the corresponding problem directories.

## Fixed inputs

Paths in the input column are relative to this directory.

| Input | Contents | Consumer |
|---|---|---|
| [Gamma33 reference tensor](four_loop_sp_edm/bmhv/retained_standard_pblock/trace_33_pblock_projected.wl) | Exact Wolfram tensor expression | [trace_33_pblock_fast_audit.wl](../script/four_loop_sp_edm/bmhv/trace_33_pblock_fast_audit.wl): fast/standard tensor comparison |
| [Fifteen-region degree table](four_loop_sp_edm/bmhv/retained_degree_reference.wl) | Wolfram region and degree expressions | [massless_reduction_completion_audit.wl](../script/four_loop_sp_edm/bmhv/massless_reduction_completion_audit.wl): degree comparison |
| [reference_numerical_runs.json](four_loop_sp_edm/finite13/reference_numerical_runs.json) | I13 numerical data and randomized standard errors | [finite13_numerical_summary.wl](../script/four_loop_sp_edm/finite13_numerical_summary.wl) |
| [stable_gauss_24_64.toml](four_loop_sp_edm/finite13/stable_gauss_24_64.toml) | I13 quadrature value and settings | [static_matching_numeric.jl](../script/four_loop_sp_edm/bmhv/static_matching_numeric.jl): 24/64 comparison |

The Halton names in `reference_numerical_runs.json` identify data rows; the consumer reads their `Data` fields. The BMHV expressions provide the tensor and degree fields used by the comparison scripts.

## Outputs and figure data

Stages read the intermediate files produced by their dependencies. The [calculation recipe](../script/reproduction.json) lists these inputs and outputs under the problem directories.

Phenomenology reads [matching_constants.toml](../script/common/matching_constants.toml). Its [checks.json](tau_pair_phenomenology/linear_axes/checks.json) records the independent Phi integral comparison, constraint-boundary checks and vector-figure checks. This record documents the figure calculation and is separate from the matching inputs.
