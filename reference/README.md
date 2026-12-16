# Reference results

These snapshots mirror the output paths under the repository root. Running
the scripts writes fresh results outside this directory. No calculation reads
the snapshots as input.

| Calculation | Reference output |
|---|---|
| Constant-field matching | [Coefficients](numer_out/four_photon_matching/matching.tsv) |
| Independent momentum calculation | [Differences](crosscheck/four_photon_momentum/out/comparison.tsv) and [checks](crosscheck/four_photon_momentum/out/comparison_checks.json) |
| Universal molecular fit | [Fit, covariance and checks](numer_out/molecular_edm/fit_results.json) |
| Tau sources and collider comparison | [Fit and contour checks](numer_out/molecular_edm/tau_source_results.json) |

The symbolic comparisons should give nine zeros. Intermediate Wolfram
expressions and file hashes are generated locally by the calculation scripts.
Fit values can vary at floating-point precision across linear algebra libraries.
