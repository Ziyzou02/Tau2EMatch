# Leading bare-coordinate evanescent coefficients

This directory calculates the one-loop mixing and two-loop physical EDM projections that determine the leading c1 and c3 coefficients. With `A=16 pi^2` and `a0=g0^2/A`, the results are `c1=u1 a0+...`, `u1=-12/155` and `c3(g0)=24 g0/(5 A)`. E33 has a zero two-loop finite projection and a zero physical admixture in the specified scheme.

These are auxiliary coefficients of a bare-operator coordinate transformation. They are distinct from the renormalized finite-subtraction coefficients `b_i` used in the manuscript, where `[E_i]_R=[E_i]_MSbar-b_i[O_eD]_MSbar`. The coefficient calculations supply mixing and projection ingredients; they do not by themselves establish the complete finite transformation of the four-loop source amplitude.

The Dirac polynomials before the auxiliary physical admixtures and the charge convention follow the accompanying manuscript. The antisymmetrized rank-three basis uses `E31=6 i B31` and `E33=2 i B33`, including the ordered placements of hatted indices. The E3 physical admixture includes `mu^(-epsilon)`. Operator subtractions use the canonical MS photon, with barred external momenta and measured photon index.

## Calculation files

| File | Function |
|---|---|
| [c1_leading_inputs.py](c1_leading_inputs.py) | Generates self-energy, E1, dipole, four-fermion and E31 one-loop integrals in separate processes. |
| [c3_projection.py](c3_projection.py) | Generates B31, B33 and rank-one two-loop projections with the shared exact BMHV engine. |
| [c3_leading.wl](c3_leading.wl) | Integrates the projections, constructs the one-loop pole matrix and solves the E31 finite zero condition. |
| [c3_rank_selection.wl](c3_rank_selection.wl) | Supplies the Clifford selection argument for the zero E33-to-E31 one-loop entry. |
| [c1_leading.wl](c1_leading.wl) | Solves the E1 two-loop finite zero condition from the one-loop inputs and E3 projections. |

## Run

From the Tau2EMatch root, run the c3 stage followed by the c1 leading stage:

```text
python -B script/run_coefficients.py --stage c3 --workers 2
python -B script/run_coefficients.py --stage c1-leading
```

The c3 stage generates the one-loop inputs and two-loop projections before evaluating `c3_leading.wl`. The c1 leading stage evaluates `c1_leading.wl` and runs the c3 stage when its result is absent.

## Inputs, scheme and outputs

The [scheme definition](../../../common/evanescent_scheme.wl) specifies zero values for c3 NLO, E33 leading/NLO, c1 u3 and further physical epsilon admixtures. These values define the finite prescription where the computed zero conditions do not fix them. The projection calculations cover E3 through two loops and the leading E1 condition through two loops.

Outputs belong to `numer_out/four_loop_sp_edm/evanescent_coefficients/`, or the corresponding directory under `BMHV_OUTPUT_ROOT`. The main expressions are `one_loop_inputs.wl`, `c3_leading.wl` and `c1_leading.wl`. The [c1 NLO entry](../c1_nlo/README.md) reads `one_loop_inputs.wl` and `c1_leading.wl`.

The calculations use Python and a Wolfram kernel. Python packages are listed in [requirements.txt](../../../requirements.txt); runtime configuration is described in the [reproduction instructions](../../../../README.md).

## Coefficient normalization and projection

Write

\[
A=16\pi^2,\qquad a_0=\frac{g_0^2}{A},\qquad
g_0=\mu^{-\epsilon}S_\epsilon^{1/2}e_0=Z_e e_{\rm MS},
\qquad P=mO_{eD}.
\]

The masses are pole masses: \(m\) is the electron mass and \(M\) is the tau mass. The auxiliary UV theory has three active charged leptons, each with charge \(-1\). The calculation uses BMHV algebra, barred external momenta and measured-photon index, and D-dimensional internal momenta and photon indices. The operator relation is \(O_B=ZO_R\).

In the MS-bar normalized operator coordinates used by this auxiliary coefficient calculation, \(T=I+\epsilon C\), \(C_{1P}=c_1\), and \(C_{31P}=c_{31}\). The E2 admixture is \(\epsilon c_2O_{eD}\). Canonical scale factors and the charges of the mixing entries are extracted consistently. The \(c_i\) are entries of this operator-coordinate transformation, distinct from the Wilson coefficients \(C_{E_i}\) in the Lagrangian. Scalar master integrals include a factor \(\exp(\gamma_E\epsilon)\) per loop.

The zero-projection condition is

\[
\lim_{\epsilon\to0}\mathcal P_{eD}\langle[E_i]\rangle=0.
\]

The calculation expands the electron three-point vertex to first order in photon momentum \(q\), extracts the dipole coefficient with tree-level \(O_{eD}\) normalized to one, applies UV and operator-mixing subtractions, and takes the static and \(\epsilon\to0\) limits. The condition constrains the electron EDM projection. It applies separately to E31 and E33.

The D-dimensional canonical dimension of E3 requires a factor \(\mu^{-\epsilon}\) in its physical admixture. This factor participates in the UV subtraction of the auxiliary coordinate calculation; the coefficient equations use the normalized \(T\) entries above. E2 and \(O_{eD}\) both have canonical dimension five, so \(c_2\) is dimensionless and does not use the \(mO_{eD}\) normalization of \(c_1\) and \(c_3\). The specified prescription sets \(c_2=0\).

The accompanying manuscript specifies the renormalized finite-subtraction prescription. The [check conventions](../../../../crosscheck/conventions.md) define the auxiliary bare-coordinate calculation and its projection normalizations.

## Operator subtraction and scheme inputs

The operator-coordinate calculation factorizes

\[
\widetilde{\mathbf O}_B=\widetilde Z[\widetilde{\mathbf O}],\qquad
\mathbf O_B=T\widetilde{\mathbf O}_B,\qquad T=I+\epsilon C,
\qquad T\widetilde Z=Z_cF.
\]

`Z_c` contains only MS poles and `F` is regular at epsilon zero. The transformed full matrix elements give the zero-projection conditions. Positive epsilon powers enter through products with UV poles. The mixing sum includes the generated evanescent, EOM and mass-counterterm directions; zero physical admixture does not remove their finite feedback. [Check conventions](../../../../crosscheck/conventions.md) give the finite-matrix equations.

For the rank-three sectors,

\[
c_{31}=\frac{g_0}{A}(v_1+v_2a_0+\cdots),\qquad
c_{33}=\frac{g_0}{A}(w_1+w_2a_0+\cdots).
\]

Here c31 is denoted c3 in the auxiliary coefficient scripts; it is not the manuscript's finite-subtraction coefficient b3. The one-loop mixing basis contains T11, T31, T33, T51, T53 and T55; the Maxwell-EOM elimination of T11 includes all charged-flavor currents and contact terms. The E31 finite two-loop projection and the effective one-loop pole of `-5` give `v1=24/5`; the E33 projection is zero. The prescription specifies `w1=v2=w2=0`.

The leading E1 condition is

\[
u_1(4+p_1-z_{11})-b_1v_1=0,
\qquad z_{11}=\frac{22}{3},\quad p_1=-7,\quad b_1=\frac16,
\]

which gives `u1=-12/155`. In this equation, `b1=1/6` is an internal one-loop mixing coefficient, stored as `w1` in the generated inputs; it is not the manuscript's dimensionful finite-subtraction coefficient `b_1`. The bare-charge factors are expanded inside the Laurent products.

| Sector | Source-counterterm order | Projection scope |
|---|---|---|
| E1 | One loop | Two-loop leading c1 condition; the [NLO entry](../c1_nlo/README.md) supplies the three-loop condition |
| E2 | One loop | [Three-loop leading-static projection](../../../three_loop_tau_edm/README.md), with c2 specified as zero |
| E31/E33 | Two loops | Two-loop projections, with next admixtures specified as zero |

The products of `u3 a0^3` with a one-loop source pole and of `v2 g0^3/A^2` with a two-loop source pole enter the four-loop source order. `C1U3=0` and `v2=w2=0` are scheme inputs, not consequences of the lower-loop zero conditions. The auxiliary c1 calculation determines the series through `a0^2`; it does not determine u3. The manuscript instead reports the renormalized finite-subtraction coefficients `b_i`. The specified zero values and the comparison scope are described in [coverage.md](../../../../crosscheck/coverage.md).

A counterterm pole of order k requires its cograph through epsilon^k, with projector denominators, scale, charge and field factors expanded consistently. Three-loop E1/E2 cographs multiplied by one-loop source poles require positive-epsilon terms; two-loop E3 cographs multiplied by double poles require epsilon squared. The [E3 forest](../evanescent_13_e3_forest.wl) includes that depth.
