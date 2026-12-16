# Coverage of the production results

This document maps checks to the calculation in [script/](../script/README.md). **Covered** means that the listed sources implement the stated calculation or comparison. It does not mean that the complete calculation has been executed in a particular checkout. Mathematical confirmation requires the generated expressions, zero residuals and numerical convergence evidence; source checks and successful process exits alone do not establish it.

## Result correspondence

Paths in the output column are relative to the project root for `numer_out/` and to `crosscheck/` for other paths.

| Production quantity and source | Check sources and entry | Expressions or outputs to compare | Coverage and independence |
|---|---|---|---|
| Three-loop transfer, [validate_result.wl](../script/three_loop_tau_edm/validate_result.wl) | `--stage three-loop`: [transfer3.py](src/transfer3.py), [combine3.wl](src/combine3.wl), [check3.wl](src/check3.wl) | `numer_out/three_loop_tau_edm/analytic_result.wl` against `results/transfer3_combined.m`; finite coefficient `19 zeta(3)/4 - 71/24`, poles and non-dipole projections | Separate diagram/algebra and FIRE route; analytic F3 master integrals |
| E2 three-loop projection, [e2.wl](../script/three_loop_tau_edm/e2.wl) | `--stage e2`: [e2_three.py](src/e2_three.py), [eval_e2.wl](src/eval_e2.wl) | `numer_out/three_loop_tau_edm/e2_result.wl` against the printed E2 Laurent series; finite part zero and positive-epsilon coefficients | Covered at leading static power through epsilon squared; production and check share algebra engines and use different reduction interfaces |
| E1 finite projection, [RG audit](../script/four_loop_sp_edm/bmhv/evanescent_13_rg_audit.wl) | `--stage e1` uses [electron-current diagrams](src/e1_three.py), [counterterms](src/e1_ct1.py) and [FIRE assembly](src/eval_r1.wl) | `results/r1.m`, finite part `23/9 + 48 zeta(3)` | Leading static electron-dipole projection |
| E3 static projection, [two-loop evaluation](../script/four_loop_sp_edm/bmhv/e3_projection.wl) | Run `python -B script/reproduce.py --run projections` at the repository root | One- and three-hatted components, Ward projections and UV poles | Uses the shared [two-loop engine](src/ct2red.py) |
| Four-loop total from [static_matching.wl](../script/four_loop_sp_edm/bmhv/static_matching.wl) and [matching.jl](../script/four_loop_sp_edm/specialfunction/matching.jl) | `--stage four-loop`: [four13.py](src/four13.py), [four22.py](src/four22.py), [ct2.py](src/ct2.py), [combine4.wl](src/combine4.wl) | `numer_out/four_loop_sp_edm/specialfunction/matching/result.toml` against the finite MS0 `BSP` in `results/combine4_symbolic.m` after master substitution; poles, unwanted projections and scale logarithms are also printed | Separate master-integral calculation of the total. The check uses pole-only MS0 subtraction; numerical agreement alone does not verify the complete finite transformation to the production prescription |
| Master-integral evaluation entering the four-loop total | `--stage secdec`, then `--stage masters`: [banana.py](src/banana.py), [masters_f4a.py](src/masters_f4a.py), [gegen_kite.py](src/gegen_kite.py), [check_ibp.wl](src/check_ibp.wl), [check_ibp2.wl](src/check_ibp2.wl), [kite_fit.wl](src/kite_fit.wl) | `results/masters_values.m`, `results/kite_fit.json`, `results/gegen_F1.json` and `secdec/*_result.json` | Closed Gamma functions, position-space/Bessel quadrature, Gegenbauer integration, sector decomposition and IBP relations provide comparisons of selected masters |
| Dipole renormalization | `--stage zmd` uses [zmd_onshell.wl](src/zmd_onshell.wl), [zeD_fc.wl](src/zeD_fc.wl) and [zeD.py](src/zeD.py) | On-shell Pauli-vertex poles and the electron EDM counterterm | The Pauli vertex controls the one-loop normalization. The electron calculation checks the BMHV dipole UV pole directly. |

The matching presentation input [matching_constants.toml](../script/common/matching_constants.toml) specifies `BSP=6.104226` with an empirical absolute allowance of `0.000021`; the manuscript displays `6.104`. The comparison must include the uncertainty from the generated independent master values. The production allowance is a numerical convergence allowance, not a statistical confidence interval or a bound on omitted perturbative terms.

## Subtraction and source coverage

The independent four-loop assembly contains the internal-photon 1+3 diagrams, both single- and double-trace 2+2 diagrams, one-loop source counterterms and two-loop four-fermion counterterms. The external-photon 1+3 contribution is analytic and has zero finite part at `mu=M`; its scale logarithm appears in the RG comparison. Zero-photon tau subloops cancel against the real-pole-mass counterterm. Photons are labelled by their electron vertices, so electron orderings do not supply an extra factorial.

`combine4.wl` groups its result as `13bare`, `13ct`, `CT2_13`, `22ST`, `22DT` and `CT2_22`. These groups are not the production `I13` and `I22` before finite conversions. A comparison of their totals does not separately validate the production sector definitions.

## Scheme correspondence

| Calculation | Prescription and data flow |
|---|---|
| [Production source matching](../script/four_loop_sp_edm/bmhv/static_matching.wl) | Signed endpoint terms, source forests, the overall electron-dipole pole subtraction and finite evanescent contributions define the physical-zero Wilson coordinate |
| [Independent source assembly](src/combine4.wl) | MS0 uses BMHV, pole-only subtraction and zero bare physical admixtures, with FIRE reduction and master-integral evaluation |

The manuscript uses the finite subtraction `[E_i]_R=[E_i]_MSbar-b_i[O_eD]_MSbar`.
The E1 comparison checks one finite projection in this prescription.

The production [evanescent assembly](../script/four_loop_sp_edm/bmhv/evanescent_static_matching.wl) contains

\[
B_{\mathrm{ev}}=-\frac{6815}{41472}
+\frac{\pi^4}{960}-\frac{\zeta(3)}{24},
\]

normalized to `e m_e C_SP (alpha/pi)^3/(8 pi^2)`. The static assembly combines this result, the ordinary dipole conversion and native integrals as specified in [script/README.md](../script/README.md).

The production electron-dipole coordinate is named `deDG`; setting it to zero is an independent matched boundary assumption in that prescription. Evanescent subtraction does not fix this input for an arbitrary underlying model. The [cograph/cutoff covariance audit](../script/four_loop_sp_edm/bmhv/evanescent_cutoff_covariance.wl) tests specified changes of cograph epsilon terms and their forests, rather than arbitrary bare-basis transformations.

## Outside this check's coverage

- The complete finite change from the MS0 source amplitude to the manuscript's renormalized finite-subtraction prescription and electron-dipole Wilson coordinate, including loop-dressed admixture insertions at the four-loop source order.
- A term-by-term correspondence between the independent diagram sectors and the production `I13`, `I22`, dimensional-region and finite evanescent terms.
- E2 at general off-shell kinematics or to all orders; E1 zero conditions beyond three loops; E3 zero conditions beyond two loops.
- General electron/tau mass ratio, finite electron momentum transfer, the full off-shell/EOM basis and higher source orders.
- A separate complete check of the timelike one-loop form factor and the constraint figure within `crosscheck/`. Their production implementations and numerical/kinematic checks are in [one_loop_tau_edm/](../script/one_loop_tau_edm) and the [timelike](../script/tau_pair_phenomenology) and [molecular](../script/molecular_edm) modules.

These scope limits identify what a comparison establishes; they do not assign an error to a result outside the comparison.
