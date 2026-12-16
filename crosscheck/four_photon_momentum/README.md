# Independent momentum-space four-photon check

This directory checks panels (b), (c) and (d), and recalculates (a) for normalization, by direct Feynman integrals. All sources and generated output stay in this directory. The calculation uses neither the Schwinger kernel nor any propagator coefficient from `script/four_photon_matching/`.

The coefficient `1/768` is not supplied to the calculation. It emerges from the photon diagrams, their parameter integrals, Wick contractions and projection. Only the final comparison stage reads the previously generated proper-time results.

## Files and execution

| File | Role |
|---|---|
| `src/common.wl` | Independent physical gamma matrices, photon/EDM vertices, local tensor and I/O |
| `src/momentum_integrals.wl` | Feynman parameters, loop shift, momentum expansion, D-dimensional tensor integrals and photon permutations |
| `src/validate_integrals.wl` | Direct checks of the radial and simplex integrals, phases and BMHV contraction |
| `src/calculate.wl` | Two photon configurations, direct/exchange diagrams, source counterterm, finite matching and Ward checks |
| `src/compare.wl` | Comparison with the proper-time outputs; records their SHA256 hashes |
| `run.ps1` | Runs each stage in an independent console kernel with `-noinit` |

From the repository root:

```powershell
./crosscheck/four_photon_momentum/run.ps1
```

Alternatively use `BMHV_WOLFRAM` or a console kernel named `math` on PATH. No FeynCalc package or numerical integration library is required. Each source stage also runs directly with `math -noinit -noprompt -script PATH`.

Generated files are in `out/`. `momentum_results.wl` retains the photon configurations, subloop matrices and individual integrated photon orderings. `comparison.tsv` gives the independently calculated coefficients and their differences from the proper-time calculation. The JSON files contain check reports. Missing, stale or failed stage reports stop the runner.

## Direct integral construction

Conventions are the same physical conventions as the main calculation: metric `(+---)`, `D=4-2 eps`, `tr(1)=4`, physical external photons, `gamma5=i gamma0 gamma1 gamma2 gamma3`, `Q_tau=-1`, `eOS>0`, pole mass `M`, MSbar `dR,CSP`, and no `1/2` in the four-fermion interaction. The Fourier convention is `A(x)=epsilon exp(-i q.x)`, so the photon field strength is `F=-i(q wedge epsilon)`.

For one ordering of `n` photons, start with the ordinary matrix chain

\[
N(k+Q_n)\not\!\varepsilon_n N(k+Q_{n-1})\cdots
\not\!\varepsilon_1 N(k),
\qquad N(p)=\not p+M,\quad Q_j=\sum_{i=1}^j q_i,\quad Q_0=0,
\]

over its `n+1` massive propagator denominators. Combine these denominators with Feynman parameters `x_0+...+x_n=1` and the factor `n!`. With `q_i -> lambda q_i`, shifting the loop momentum gives

\[
\overline Q=\sum_{j=0}^n x_j Q_j,\qquad
v_j=Q_j-\overline Q,\qquad
V=\sum_{j=0}^n x_j Q_j^2-\overline Q^2,
\]

and the Euclidean denominator

\[
(k_E^2+M^2-\lambda^2V)^{n+1}.
\]

The numerators become `slash(k)+M+lambda slash(v_j)`. Expand this rational integrand to degree `n` in `lambda`. The required leading terms have either zero or two loop slashes. Both the numerator expansion and denominator expansion are included. All `n!` photon orderings are explicitly summed; this permutation count is separate from the Feynman-parameter factorial.

For two loop slashes separated by a barred Dirac word `A`, use

\[
\langle\not k A\not k\rangle_E
=-\frac{k_E^2}{D}
\left[\sum_{a=0}^3 g_{aa}\gamma^a A\gamma^a
+(D-4)\gamma_5 A\gamma_5\right].
\]

The second term retains the hatted BMHV contribution. No four-dimensional replacement of a divergent tensor integral is made. The scalar radial integrals are

\[
\int\frac{d^Dk_E}{(2\pi)^D}
\frac{(k_E^2)^r}{(k_E^2+M^2)^N}
=\frac{(M^2)^{D/2+r-N}}{(4\pi)^{D/2}}
\frac{\Gamma(D/2+r)\Gamma(N-D/2-r)}{\Gamma(D/2)\Gamma(N)}.
\]

After extracting the common MSbar factor, the code uses Gamma-function recurrence to reduce these moments to polynomials/rational functions of `eps` times `Gamma[eps]`. Simplex integration is exact:

\[
\int_{x_i\ge0,\,\sum_{i=1}^n x_i\le1}
d^n x\prod_{i=1}^n x_i^{a_i}
=\frac{\prod_i a_i!}{(n+\sum_i a_i)!}.
\]

This produces the integrated matrices `H_I` for each labelled photon subset. The contact amplitude is then constructed directly from

\[
C_{SP}\sum_I\left[
\operatorname{tr}H_I\operatorname{tr}(i\gamma_5H_{\bar I})
-\operatorname{tr}(H_I i\gamma_5 H_{\bar I})\right],
\]

with subset sizes `1,3` for panel (c) and `2` for panel (d). Panel (a) uses the explicit EDM photon vertex and the closed-fermion-loop minus sign. The one-photon source matrix independently determines the pole counterterm used in (b). Dividing by the multilinear four-photon vertex of `(F.F)(F.Fdual)` extracts the coefficient, without an assumed matching prefactor.

## Independent checks and scope

- Exact calculations use two nondegenerate off-shell photon configurations, each obeying momentum conservation. One uses two momentum axes; the other has generic integer four-vectors. The extracted regulated coefficients agree.
- Ward substitutions are performed on the integrated Feynman subloop matrices themselves: all photon ports of selected generic one-, two- and three-photon subloops are checked before projection onto a local operator.
- All lower Taylor degrees are checked: `H1` at degree zero, `H2` at degrees zero and one, and `H3` at degrees zero, one and two. These auxiliary tests include rank-four tensor integration. Its three angular pairings retain both barred and hatted contractions.
- Seven radial integrals are independently evaluated as beta integrals, and simplex moments are checked against direct integration in one, two and three parameters.
- An explicit extra spacelike gamma matrix in an eight-dimensional representation checks the hatted contraction on all 16 barred Clifford basis words. The rank-four rule is also checked against explicit D=5 matrices and its symbolic-D normalization. These algebra checks do not change `tr(1)=4` in the regulated calculation.
- The source matrix is proportional to the EDM vertex for each of the four photons, with the same mixing coefficient. Poles cancel between (b) and (c), and the finite total has zero scale derivative at the retained order.

The calculation determines only the leading local `F^4` coefficient. It is not the full amplitude at arbitrary external momenta. `AllEpsilon` in the output means the exact dimensional-regulator dependence of this Taylor coefficient. Two exact configurations and the Ward tests check the coefficient without constructing a fully symbolic four-index amplitude for arbitrary momenta.

## Results

For presentation only, define

\[
P=\frac{e^4 C_{SP}}{768\pi^4M^2},\qquad
R_n=e^{(\gamma_E+L_\mu)\epsilon}\Gamma(n+\epsilon),\qquad
L_\mu=\log\frac{\mu^2}{M^2}.
\]

The independent momentum integrals give

\[
C_{\gamma^4}^{(a)}=-\frac{e^3d_R}{96\pi^2M^3}R_2,
\qquad\delta d_R=\frac{e M C_{SP}}{8\pi^2\epsilon},
\]

\[
C_{\gamma^4}^{(b)}=-P\frac{R_2}{\epsilon},\qquad
C_{\gamma^4}^{(c)}=P R_0R_2,\qquad
C_{\gamma^4}^{(d)}=-P R_1^2.
\]

The direct and exchange contributions to (d) are `-2 P R_1^2` and `+P R_1^2`. All nine recorded comparisons with the proper-time outputs vanish identically, including the full epsilon dependence of (b) and (c). The finite result is

\[
C_{\gamma^4}(\mu)=-\frac{e^3d_R(\mu)}{96\pi^2M^3}
+\frac{e^4C_{SP}}{768\pi^4M^2}
\left(\log\frac{\mu^2}{M^2}-1\right).
\]

Panel (a) also agrees with Eq. (3) of [Ema, Gao and Pospelov, arXiv:2108.05398](https://arxiv.org/abs/2108.05398). This literature value is used only as a final check.
