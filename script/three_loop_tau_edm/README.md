# Three-loop local-dipole and E2 transfer

This directory calculates the local tau-dipole transfer and the hatted-dipole E2 projection at leading static power in BMHV. The amplitudes include the electron mass and external-momentum terms required by the physical electron EDM.

## Contents

| Files | Function |
|---|---|
| [run_all.wl](run_all.wl) | Runs the local-dipole calculation and its checks in separate Wolfram kernels. |
| [derive.wl](derive.wl), [compute_family.wl](compute_family.wl) | Construct amplitudes and projected integral families. |
| [ibp_litered.wl](ibp_litered.wl), [integrate_projections.wl](integrate_projections.wl) | Reduce and integrate the projected amplitudes. |
| [finite_constants.jl](finite_constants.jl) | Evaluates the finite numerical constant. |
| [e2.py](e2.py), [e2.wl](e2.wl) | Generate and evaluate the eighteen internal-dipole diagrams for E2. |
| [reduction.wl](reduction.wl) | Builds LiteRed bases and reduces scalar integral targets. |
| [ward_checks.wl](ward_checks.wl), [charge_conjugation_checks.wl](charge_conjugation_checks.wl), [validate_result.wl](validate_result.wl) | Check Ward identities, charge-conjugation cancellations and the transfer result. |
| [vendor/](vendor/README.md) | LiteRed2/RNL version record and installation instructions. |
| [Project.toml](Project.toml), [Manifest.toml](Manifest.toml) | Julia environment for numerical evaluation. |

## Run

From the Tau2EMatch root:

```text
python -B script/reproduce.py --run three-loop
python -B script/reproduce.py --run projections
```

The first command calculates the ordinary local-dipole transfer. The second runs the E2 and E3 projections. E2 uses the shared [diagram engine](../../crosscheck/src/e2_three.py), scalar F3 targets and exact Gamma-function master integrals.

## Inputs and outputs

Outputs belong to `numer_out/three_loop_tau_edm/`.

The E2 calculation writes `e2_result.wl`, `e2_result.json` and `e2_status.json`, including the Laurent series and Boolean checks. Its finite physical projection is zero at this order; the series includes positive epsilon powers through epsilon squared for source forests. The local counterterm inventory describes this leading-static projection.

## Dependencies

The symbolic calculations use a Wolfram kernel, FeynCalc and an external LiteRed2/RNL installation. Follow [the setup instructions](vendor/README.md) to place the pinned sources in `vendor/rnlg-LiteRed2-f029531/Source/`. Some entry points support `BMHV_LITERED_SOURCE`; the full workflow requires the documented local path. Python dependencies are listed in [requirements.txt](../requirements.txt); Julia dependencies are defined by the local project files. Interpreter selection and stage commands are described in the [reproduction instructions](../../README.md).


## E2 normalization and scope

The E2 electron-dipole projection is

\[
\mathcal P_{eD}(E_2^{(3)})
=\frac mM\left(\frac\alpha\pi\right)^3 X(\epsilon),\qquad
X(\epsilon)=\epsilon\frac{13+60\zeta(3)}{288}
+\epsilon^2\frac{69-2\pi^4+212\zeta(3)}{192}+O(\epsilon^3).
\]

Here m and M are the electron and tau pole masses. E2 and the physical electron-dipole operator have canonical dimension five. The finite projection vanishes at three loops and leading static power.

The source mixes into E2 at one loop. Its pole multiplies the positive-epsilon terms above to contribute to finite four-loop matching even when the finite E2 projection vanishes. `e2.wl` checks the lower-photon projections and local counterterm classification, exports `CountertermInventory`, and sets `FullOffshellMixingMatrixComputed` to `False`.

The FIRE check is `python -B crosscheck/run.py --stage e2 --execute`. Production and cross-check paths share the diagram engine and use separate reduction interfaces, as described in [coverage](../../crosscheck/coverage.md).
