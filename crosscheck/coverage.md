# Coverage of the production results

This document maps checks to the calculation in [script/](../script/README.md). **Covered** means that the listed sources implement the stated calculation or comparison. It does not mean that the complete calculation has been executed in a particular checkout. Mathematical confirmation requires the generated expressions, zero residuals and numerical convergence evidence; source checks and successful process exits alone do not establish it.

## Result correspondence

Paths in the output column are relative to the project root for `numer_out/` and to `crosscheck/` for other paths.

| Production quantity and source | Check sources and entry | Expressions or outputs to compare | Coverage and independence |
|---|---|---|---|
| Three-loop transfer, [validate_result.wl](../script/three_loop_tau_edm/validate_result.wl) | `--stage three-loop`: [transfer3.py](src/transfer3.py), [combine3.wl](src/combine3.wl), [check3.wl](src/check3.wl) | `numer_out/three_loop_tau_edm/analytic_result.wl` against `results/transfer3_combined.m`; finite coefficient `19 zeta(3)/4 - 71/24`, poles and non-dipole projections | Separate diagram/algebra and FIRE route; analytic F3 master integrals |
| E2 three-loop projection, [e2.wl](../script/three_loop_tau_edm/e2.wl) | `--stage e2`: [e2_three.py](src/e2_three.py), [eval_e2.wl](src/eval_e2.wl) | `numer_out/three_loop_tau_edm/e2_result.wl` against the printed E2 Laurent series; finite part zero and positive-epsilon coefficients | Covered at leading static power through epsilon squared; production and check share algebra engines and use different reduction interfaces |
| Auxiliary bare-coordinate c1, c3 and E33 zero projection, [evanescent_coefficients/](../script/four_loop_sp_edm/bmhv/evanescent_coefficients/README.md) | [me1loop.py](src/me1loop.py), [me_B3.py](src/me_B3.py), [eval_meB3.wl](src/eval_meB3.wl), [e1_open_penguin.wl](src/e1_open_penguin.wl), [e3_one.py](c1_g0_4/src/e3_one.py) | One-loop mixing and two-loop projections; `u1=-12/155`, `c3=24 g0/(5*16 pi^2)`, zero E33 finite projection | Ingredient sources are available; `run.py --stage all` does not schedule this entire set as a separate leading-c3 stage. The complete execution entry is `python -B script/run_coefficients.py --stage all` from the project root, using shared engines |
| Auxiliary bare-coordinate c1 NLO, [evaluate.wl](../script/four_loop_sp_edm/bmhv/c1_nlo/evaluate.wl) | `--stage c1`: [eval_r1.wl](c1_g0_4/src/eval_r1.wl), two-loop diagram sources, [assemble.wl](c1_g0_4/src/assemble.wl) | Production `results/assembly.wl` under the c1 NLO work directory against `c1_g0_4/results/assemble.m`; `c1_2=(66960 zeta(3)+3836)/8835`, `k11=19/54`, `K=8/3`, `r1=23/9+48 zeta(3)` | Coefficient equations and FIRE reduction are available; diagram and forest engines are shared with production |
| Two-loop mixing constants used in c1 | `--stage c1-gauge`: [assemble_gauge.wl](c1_g0_4/src/assemble_gauge.wl) | One- and two-loop E1, E1-to-E31 and physical-dipole pole coefficients at `FL2_XI=0` and `FL2_XI=1` | Gauge-parameter check within the same implementation |
| Four-loop total from [static_matching.wl](../script/four_loop_sp_edm/bmhv/static_matching.wl) and [matching.jl](../script/four_loop_sp_edm/specialfunction/matching.jl) | `--stage four-loop`: [four13.py](src/four13.py), [four22.py](src/four22.py), [ct2.py](src/ct2.py), [combine4.wl](src/combine4.wl) | `numer_out/four_loop_sp_edm/specialfunction/matching/result.toml` against the finite MS0 `BSP` in `results/combine4_symbolic.m` after master substitution; poles, unwanted projections and scale logarithms are also printed | Separate master-integral calculation of the total. The check uses MS0 with `c_i=0`; numerical agreement alone does not verify the complete finite transformation to the production prescription |
| Master-integral evaluation entering the four-loop total | `--stage secdec`, then `--stage masters`: [banana.py](src/banana.py), [masters_f4a.py](src/masters_f4a.py), [gegen_kite.py](src/gegen_kite.py), [check_ibp.wl](src/check_ibp.wl), [check_ibp2.wl](src/check_ibp2.wl), [kite_fit.wl](src/kite_fit.wl) | `results/masters_values.m`, `results/kite_fit.json`, `results/gegen_F1.json` and `secdec/*_result.json` | Closed Gamma functions, position-space/Bessel quadrature, Gegenbauer integration, sector decomposition and IBP relations provide comparisons of selected masters |
| BMHV Dirac algebra and renormalization inputs | `--stage dirac`, `--stage zmd`: [test_dirac_fc.wl](src/test_dirac_fc.wl), [test_dirac.py](src/test_dirac.py), [zmd_onshell.wl](src/zmd_onshell.wl), [zeD_fc.wl](src/zeD_fc.wl), [zeD.py](src/zeD.py) | Python trace values against FeynCalc and the displayed on-shell pole/renormalization expressions | Checks of the algebra engine and normalization, not a second evaluation of every production diagram |

The matching presentation input [matching_constants.toml](../script/common/matching_constants.toml) specifies `BSP=6.104226` with an empirical absolute allowance of `0.000021`; the manuscript displays `6.104`. The comparison must include the uncertainty from the generated independent master values. The production allowance is a numerical convergence allowance, not a statistical confidence interval or a bound on omitted perturbative terms.

## Subtraction and source coverage

The independent four-loop assembly contains the internal-photon 1+3 diagrams, both single- and double-trace 2+2 diagrams, one-loop source counterterms and two-loop four-fermion counterterms. The external-photon 1+3 contribution is analytic and has zero finite part at `mu=M`; its scale logarithm appears in the RG comparison. Zero-photon tau subloops cancel against the real-pole-mass counterterm. Photons are labelled by their electron vertices, so electron orderings do not supply an extra factorial.

`combine4.wl` groups its result as `13bare`, `13ct`, `CT2_13`, `22ST`, `22DT` and `CT2_22`. These groups are not the production `I13` and `I22` before finite conversions. A comparison of their totals does not separately validate the production sector definitions.

## Scheme correspondence

| Calculation | Prescription and data flow |
|---|---|
| [Auxiliary bare coefficients](../script/four_loop_sp_edm/bmhv/evanescent_coefficients/README.md) | `O0=(1+epsilon C) Otilde0`; the stated electron-dipole zero conditions determine the leading coefficients and c1 NLO |
| [Production source matching](../script/four_loop_sp_edm/bmhv/static_matching.wl) | Signed endpoint terms, source forests, the overall electron-dipole pole subtraction and finite evanescent contributions define the physical-zero Wilson coordinate |
| [Independent source assembly](src/combine4.wl) | MS0 uses BMHV, pole-only subtraction and zero bare physical admixtures, with FIRE reduction and master-integral evaluation |

The manuscript defines the renormalized finite subtraction `[E_i]_R=[E_i]_MSbar-b_i[O_eD]_MSbar`. Its `b_i` are distinct from the auxiliary bare-coordinate `c_i`, and from internal mixing variables such as `b1=1/6` in the coefficient equations. The bare-coordinate coefficient results must not be identified directly with the manuscript's finite-subtraction coefficients.

The common projection `r1=23/9+48 zeta(3)` appears in the [production RG audit](../script/four_loop_sp_edm/bmhv/evanescent_13_rg_audit.wl), [c1 evaluator](../script/four_loop_sp_edm/bmhv/c1_nlo/evaluate.wl) and [independent E1 projection](c1_g0_4/src/eval_r1.wl). Agreement of this intermediate expression is narrower than equality of complete matching prescriptions.

The production [evanescent assembly](../script/four_loop_sp_edm/bmhv/evanescent_static_matching.wl) contains

\[
B_{\mathrm{ev}}=-\frac{6815}{41472}
+\frac{\pi^4}{960}-\frac{\zeta(3)}{24},
\]

normalized to `e m_e C_SP (alpha/pi)^3/(8 pi^2)`. The static assembly combines this result, the ordinary dipole conversion and native integrals as specified in [script/README.md](../script/README.md). It consumes the evanescent-sector output rather than the coefficient evaluator's `results/assembly.wl`. Separate files and the absence of a direct import do not establish a missing physical contribution.

The coefficient prescription explicitly sets `C2`, `C3NLOScheme`, `C33Leading`, `C33Next`, `C1U3` and `FurtherPhysicalAdmixtures` to zero. These values specify admixtures beyond the coefficients fixed by the computed zero conditions. Their loop-order meaning is described in the [coefficient README](../script/four_loop_sp_edm/bmhv/evanescent_coefficients/README.md).

The production electron-dipole coordinate is named `deDG`; setting it to zero is an independent matched boundary assumption in that prescription. Evanescent subtraction does not fix this input for an arbitrary underlying model. The [cograph/cutoff covariance audit](../script/four_loop_sp_edm/bmhv/evanescent_cutoff_covariance.wl) tests specified changes of cograph epsilon terms and their forests, rather than arbitrary bare-basis transformations.

## Outside this check's coverage

- The complete finite change from the MS0 source amplitude to the manuscript's renormalized finite-subtraction prescription and electron-dipole Wilson coordinate, including loop-dressed admixture insertions at the four-loop source order. The c1 zero-projection calculation and the MS0 four-loop calculation do not by themselves supply this transformation.
- A term-by-term correspondence between the independent diagram sectors and the production `I13`, `I22`, dimensional-region and finite evanescent terms.
- An independent derivation of scheme choices such as c1's `u3=0`, c3's next coefficient and further zero physical admixtures. These are inputs in [evanescent_scheme.wl](../script/common/evanescent_scheme.wl), not outputs of the covered lower-loop zero conditions.
- E2 at general off-shell kinematics or to all orders; E1 zero conditions beyond three loops; E3 zero conditions beyond two loops.
- General electron/tau mass ratio, finite electron momentum transfer, the full off-shell/EOM basis and higher source orders.
- A separate complete check of the timelike one-loop form factor and the constraint figure within `crosscheck/`. Their production implementations and numerical/kinematic checks are in [one_loop_tau_edm/](../script/one_loop_tau_edm) and [tau_pair_phenomenology/](../script/tau_pair_phenomenology).

These scope limits identify what a comparison establishes; they do not assign an error to a result outside the comparison.
