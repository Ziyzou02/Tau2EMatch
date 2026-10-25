# Calculation conventions

These conventions define the calculations in `crosscheck/`. The [coverage table](coverage.md) maps them to [script/](../script/README.md) and distinguishes shared implementations from separate evaluations.

## Space-time and BMHV algebra

- Metric `g=diag(+,-,-,-)` and `D=4-2 epsilon`; `tr 1=4`.
- `g=gbar+ghat`, `gamma=gammabar+gammahat`, `gamma5=i gammabar^0 gammabar^1 gammabar^2 gammabar^3`, `{gamma5,gammabar}=0` and `[gamma5,gammahat]=0`.
- `sigma^{mu nu}=i[gamma^mu,gamma^nu]/2`; barred and hatted sigma matrices use only their respective gamma matrices.
- FeynCalc uses `FCSetDiracGammaScheme["BMHV"]` and its default `$LeviCivitaSign=-1`. A CP-odd projection pairs the tau-side gamma5 with the electron projector; trace comparisons use the same epsilon-tensor convention on both sides.
- External momenta and the measured photon index are barred. Loop momenta, internal photon indices and internal contractions are D dimensional. FeynCalc objects are `FV,GA,GS` for barred, `FVD,GAD,GSD` for D dimensional and `FVE,GAE,GSE` for hatted quantities.

## Fields, vertices and projection

There are three charged leptons with `Q_e=Q_mu=Q_tau=-1`, `e>0`, `alpha=e^2/(4 pi)`, and pole masses `m=m_e`, `M=m_tau`. The QED vertex is `-i e Q gamma^mu`. Fermion and photon propagators are `i (kslash+m)/(k^2-m^2+i0)` and `-i g_{mu nu}/(k^2+i0)` in Feynman gauge. The c1 gauge comparison uses `FL2_XI=0` and `FL2_XI=1`.

The CP-odd interaction is `C_SP (taubar tau)(taubar i gamma5 tau)+d_tau O_tauD`, with

\[
O_{fD}=-\frac{i}{2}(\bar f\bar\sigma^{\mu\nu}\gamma^5 f)\bar F_{\mu\nu}.
\]

A dipole photon with incoming momentum `q` has vertex `i d sigmabar^{mu nu} q_nu gamma5`. The amputated rule is `-i Gamma^mu`, so `Gamma_e^mu` contains `-d_e sigmabar^{mu nu} q_nu gamma5`. For electron momentum `p -> p'`, `q=p'-p` is incoming; the manuscript's outgoing probe has `q_e=p-p'=-q`.

The four-tau vertex is `i C_SP`. Wick contractions treat the scalar and pseudoscalar bilinears as two vertices at one point. A double closed trace has sign `+1`, a single closed trace has sign `-1`, and each distinct photon assignment is counted once. Electron-vertex labels fix photon orderings; there is no additional factorial. The real-pole-mass condition cancels the constant pseudoscalar tau-mass insertion from zero-photon tau subloops.

The electron-dipole projection keeps first order in the probe momentum and leading power in `m/M`, including the terms linear in external electron momentum. [projector.wl](src/projector.wl) implements the on-shell identities. For the projected coefficients, physical transversality requires `a2=b3=b4=b1+b2=0`; these combinations are evaluated separately from the dipole coefficient.

## Loop normalization and subtraction

`g0=mu^(-epsilon) S_epsilon^(1/2) e0=Z_e e_MS`, where `S_epsilon=(4 pi)^epsilon exp(-gamma_E epsilon)`. The canonical MS photon field is used in the operator mixing. Bare four-fermion coefficients carry `mu^(2 epsilon) S_epsilon^(-1)` and bare dipoles carry `mu^epsilon S_epsilon^(-1/2)`.

The scalar integrals use the Minkowski measure `d^D k/(i pi^(D/2))`, with `M=1`. The assemblers multiply L-loop scalar integrals by `exp(L gamma_E epsilon)` and the appropriate scale power. The conversion to amplitudes includes `(i/(16 pi^2))^L`. Bare-charge renormalization factors remain inside Laurent products in the evanescent sector.

The four-loop reference prescription **MS0** subtracts the pole part of every UV subdivergence with its full D-dimensional Dirac structure, uses no finite counterterms and sets the bare physical evanescent admixtures to zero. [combine4.wl](src/combine4.wl) computes this prescription. A comparison with a different evanescent prescription requires the associated finite changes of operators and Wilson coefficients; the complete four-loop change is outside this directory's coverage.

The three-loop transfer and four-loop source normalizations are

\[
\delta d_e^{(3)}=A_3\frac mM\left(\frac\alpha\pi\right)^3d_\tau,
\qquad A_3=\frac{i}{64}(a_1-i b_2),
\]
\[
\delta d_e^{(4)}=\frac{e m C_{SP}}{8\pi^2}
\left(\frac\alpha\pi\right)^3B_{SP},
\qquad B_{SP}=\frac{a_1-i b_2}{128}.
\]

The displayed charge choice is `Q_e=Q_tau=-1`. `A3=19 zeta(3)/4-71/24` is the production comparison target. The external- and internal-photon transfer parts are `2 zeta(3)-7/4` and `(66 zeta(3)-29)/24`.

## Auxiliary bare-coordinate evanescent coefficients

The coefficient checks below use a bare-coordinate prescription. The manuscript instead defines renormalized finite subtractions `[E_i]_R=[E_i]_MSbar-b_i[O_eD]_MSbar`. The `c_i` below are not those finite `b_i`; shared zero-projection ingredients do not supply the complete finite transformation between the source prescriptions. The [coverage table](coverage.md) states the available comparisons.

Write `A=16 pi^2`, `a0=g0^2/A` and `P=m O_eD`. The bare polynomials are

\[
E_1=\widetilde E_1+\epsilon c_1P,\qquad
E_2=\widetilde E_2+\epsilon c_2O_{eD},\qquad
E_3=\widetilde E_3+\epsilon\mu^{-\epsilon}c_3P.
\]

`E1tilde=(taubar gammahat^nu i gamma5 tau) partial^mu F_{mu nu}` and `E2tilde=-(i/2)(taubar sigmahat^{mu nu} gamma5 tau) Fhat_{mu nu}`. `E3tilde` uses `Gamma_{ab rho}=gamma_[a gamma_b gamma_rho]` with `1/3!` and is split into E31 and E33 by the number of hatted indices. In the antisymmetrized basis, `E31=6 i B31` and `E33=2 i B33`. Canonical scale factors are extracted into common operator coordinates before the coefficient equations are formed.

Operator renormalization has direction `O_{A,0}=sum_B Z_AB [O_B]`. The finite electron-dipole projection of `[E_i]`, including mixing counterterms, is zero at the loop orders specified in [coverage](coverage.md). Other matrix elements are not fixed by this condition.

In these coordinates the coefficient calculation uses

\[
T=1+\epsilon C,\qquad T\widetilde Z=ZF,\qquad [O]=F[\widetilde O],
\]

where `Ztilde` and `Z` contain only poles and `F` is regular at `epsilon=0`. Positive epsilon powers of `F` contribute when multiplied by higher-order poles. This coefficient equation does not by itself transform the full four-loop source amplitude.

With `c1=u1 a0+u2 a0^2+...` and `c3=(g0/A)(v1+v2 a0+...)`, the equations are

\[
u_1(4+p_1-z_{11})-\frac16v_1=0,
\]
\[
u_2=\frac3{19}\left[r_1+u_1(6+p_{21}+K-h_{21})-v_1k_{11}-\frac16v_2\right].
\]

The inputs are `z11=22/3`, `p1=-7`, `v1=24/5`, `v2=0`, `r1=23/9+48 zeta(3)`, `h21=1379/27`, `p21=217/12`, `K=8/3` and `k11=19/54`. Here `K` is the finite projection of generated electron-hatted/EOM directions. [assemble.wl](c1_g0_4/src/assemble.wl) obtains the two-loop mixing entries from its evaluated diagrams. The comparison targets for this auxiliary coefficient calculation are

\[
u_1=-\frac{12}{155},\qquad
u_2=\frac{66960\zeta(3)+3836}{8835},\qquad
c_2=0,\qquad c_3=\frac{24g_0}{5A}.
\]

The E2 leading-static series, normalized by `(m/M)(alpha/pi)^3`, is

\[
X(\epsilon)=\epsilon\frac{13+60\zeta(3)}{288}
+\epsilon^2\frac{69-2\pi^4+212\zeta(3)}{192}+O(\epsilon^3).
\]

Its finite part is zero; its positive-epsilon coefficients enter source-pole products. Zero values for c1 `u3`, c3's next term and additional physical admixtures are scheme inputs in [evanescent_scheme.wl](../script/common/evanescent_scheme.wl), not higher-loop zero-condition outputs.

## Scalar families and master classes

The propagator lists use `M=1`; entries after the vertical bar are irreducible scalar products:

```text
F4a: lA^2-1, (lA+k1)^2-1, lB^2-1, (lB+k2)^2-1,
     (lB+k1+k2)^2-1, k1^2, k2^2, (k1+k2)^2
     | (lA+lB)^2, (lA+k2)^2
F3:  l^2-1, (l+k1)^2-1, (l+k1+k2)^2-1,
     k1^2, k2^2, (k1+k2)^2
F2:  lB^2-1, (lB+k)^2-1, k^2
```

For F4b masters with zero ISP powers, the map is `lA'=lB`, `lB'=-(lA+k1)`, `k1'=k1+k2`, `k2'=-k2`; F4a lines 1 through 8 correspond to F4b lines `4,5,2,3,1,8,7,6`. [f4b_map.py](src/f4b_map.py) and [prepare_f4b_images.wl](src/prepare_f4b_images.wl) implement the mapping.

The 24 F4a masters are grouped by factorization and momentum relabelling. [combine4.wl](src/combine4.wl) contains the complete index-to-class mapping; [masters_f4a.py](src/masters_f4a.py) and [masters_values.py](src/masters_values.py) evaluate and export their Laurent coefficients.

| Class | Definition or representative first eight indices | Evaluation |
|---|---|---|
| `A0^4` | Product of four tadpoles, `A0=-Gamma(-1+epsilon)` | Gamma functions |
| `A0*Ta` | Tadpole times the three-loop `(M,M,0,0)` banana | Gamma functions |
| `RING` | `1,1,0,1,1,0,1,1`; two massive bubbles and one massless bubble | Momentum-space bubble integration and large-momentum expansion |
| `BAN5` | `1,1,1,0,1,0,1,0`; five-line `(M,M,M,M,0)` banana | Position-space Bessel integration |
| `BAN5d` | `1,1,1,0,2,0,1,0`; one squared massive banana line | Position-space Bessel integration |
| `A0*BAN4` | `1,1,1,1,1,0,0,0`; tadpole times the four-massive-line banana | Position-space Bessel integration |
| `KITE` | `1,1,1,1,1,0,1,1` | Sector decomposition and IBP/Gegenbauer constraints |

The F3 masters are `j[F3,1,1,1,0,0,0]=A0^3` and three equivalent integrals with indices `0,1,1,1,0,1`, `1,0,1,1,1,0`, `1,1,0,0,1,1`, each equal to

\[
M_2=\frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2
\Gamma(-2+3\epsilon)\Gamma(-1+2\epsilon)^2}
{\Gamma(2-\epsilon)\Gamma(-2+4\epsilon)}.
\]

The banana and RING methods evaluate integrals at complex epsilon and extract Laurent coefficients by a discrete Cauchy formula. KITE uses pySecDec and a fit to independent integral/IBP constraints in [kite_fit.wl](src/kite_fit.wl). The fit supplies uncertainties, and the matching propagates their absolute contributions. Neither working precision nor the number of stored digits specifies the numerical accuracy.
