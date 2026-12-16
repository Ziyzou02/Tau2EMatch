# Calculation conventions

These conventions define the calculations in `crosscheck/`. The [coverage table](coverage.md) maps them to [script/](../script/README.md) and distinguishes shared implementations from separate evaluations.

## Space-time and BMHV algebra

- Metric `g=diag(+,-,-,-)` and `D=4-2 epsilon`; `tr 1=4`.
- `g=gbar+ghat`, `gamma=gammabar+gammahat`, `gamma5=i gammabar^0 gammabar^1 gammabar^2 gammabar^3`, `{gamma5,gammabar}=0` and `[gamma5,gammahat]=0`.
- `sigma^{mu nu}=i[gamma^mu,gamma^nu]/2`; barred and hatted sigma matrices use only their respective gamma matrices.
- FeynCalc uses `FCSetDiracGammaScheme["BMHV"]` and its default `$LeviCivitaSign=-1`. A CP-odd projection pairs the tau-side gamma5 with the electron projector; trace comparisons use the same epsilon-tensor convention on both sides.
- External momenta and the measured photon index are barred. Loop momenta, internal photon indices and internal contractions are D dimensional. FeynCalc objects are `FV,GA,GS` for barred, `FVD,GAD,GSD` for D dimensional and `FVE,GAE,GSE` for hatted quantities.

## Fields, vertices and projection

There are three charged leptons with `Q_e=Q_mu=Q_tau=-1`, `e>0`, `alpha=e^2/(4 pi)`, and pole masses `m=m_e`, `M=m_tau`. The QED vertex is `-i e Q gamma^mu`. Fermion and photon propagators are `i (kslash+m)/(k^2-m^2+i0)` and `-i g_{mu nu}/(k^2+i0)` in Feynman gauge.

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

## Static projections

The E1 check combines the electron-current contribution with the one-loop
counterterm. The finite coefficient in units of `m (alpha/(4 pi))^3` is
`23/9 + 48 zeta(3)`.

The E2 leading-static series, normalized by `(m/M)(alpha/pi)^3`, is

\[
X(\epsilon)=\epsilon\frac{13+60\zeta(3)}{288}
+\epsilon^2\frac{69-2\pi^4+212\zeta(3)}{192}+O(\epsilon^3).
\]

Its finite part is zero; its positive-epsilon coefficients enter source-pole products.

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

For F4b masters with zero ISP powers, the map is `lA'=lB`, `lB'=-(lA+k1)`, `k1'=k1+k2`, `k2'=-k2`; F4a lines 1 through 8 correspond to F4b lines `4,5,2,3,1,8,7,6`. [prepare_f4b_images.wl](src/prepare_f4b_images.wl) checks the ISP powers after the F4b reduction and writes the F4a targets for [combine4.wl](src/combine4.wl).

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
