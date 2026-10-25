(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Standalone independent master derivation and normalization checks. *)

Module[{root, out, eps, x, L, u, t, aa, bb, cc, radial, beta, bubble, d, derived, tadDerived,
     exact, seriesE, seriesT, a, ae, ae2, eFinite, eBareFinite, checks, record, canonical},
    root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
    out = FileNameJoin[{root, "numer_out", "three_loop_tau_edm"}];

    (* Imports: packages and retained inputs *)

    Get[FileNameJoin[{root, "script", "three_loop_tau_edm", "master_integrals.wl"}]];
(* Evaluate the generic convergent integrals, then analytically continue.
   The original E integral is absolutely convergent for 2<D<8/3.
   Thus its all-epsilon expression follows in a nonempty common domain. *)

    (* Calculation *)

    radial = Integrate[t ^ (bb - 1) / (1 + t) ^ cc, {t, 0, Infinity}, Assumptions -> cc > bb
         > 0];
    beta = Integrate[u ^ (aa - 1) (1 - u) ^ (aa - 1), {u, 0, 1}, Assumptions -> aa > 0];
    d = 4 - 2 eps;
    bubble = Gamma[2 - d / 2] Gamma[d / 2 - 1] ^ 2 / Gamma[d - 2];
(* Massless bubble: bubble (t^2)^(d/2-2).
   Massive bubble: Gamma[2-d/2] integral du (x+u(1-u)t^2)^(d/2-2).
   The t radial measure divides by Gamma[d/2]. *)
    derived = bubble Gamma[2 - d / 2] x ^ (3 d / 2 - 4) / Gamma[d / 2] * (radial /. {bb ->
        d - 2, cc -> 2 - d / 2}) * (beta /. aa -> 3 - d);
    tadDerived = x ^ (d / 2 - 1) / Gamma[d / 2] (radial /. {bb -> d / 2, cc -> 1});
    exact = FourLoop`ThreeLoopEDMMasters`BasketballExact[x, eps];
    seriesE = FourLoop`ThreeLoopEDMMasters`MasterSeries["Basketball", eps, 2, L];
    seriesT = FourLoop`ThreeLoopEDMMasters`MasterSeries["TadpoleProduct", eps, 2, L];
(* Independent comparison against Martin/Robertson 1610.07720v3,
   equations 2.8-2.10, 3.5-3.8, and 5.29, for x=1 and L=0.
   These values are used ONLY AFTER the exact Gamma result was derived. *)
    a = L - 1;
    ae = -L^2 / 2 + L - 1 - Pi^2 / 12;
    ae2 = L^3 / 6 - L^2 / 2 + (1 + Pi^2 / 12) L - 1 - Pi^2 / 12 + Zeta[3] / 3;
    eFinite = 8 Zeta[3] / 3 - 89/24 - 3 L / 4 + 3 L^2 / 2 - L^3 / 3;
    eBareFinite = eFinite + 2 a ae - (ae + ae2) + ae / 2;
    canonical[z_] := z /. {eps -> FourLoop`ThreeLoopEDMMasters`eps, x -> FourLoop`ThreeLoopEDMMasters`x,
         L -> FourLoop`ThreeLoopEDMMasters`L, aa -> FourLoop`ThreeLoopEDMMasters`a, bb -> FourLoop`ThreeLoopEDMMasters`b,
         cc -> FourLoop`ThreeLoopEDMMasters`c};
    checks = <|"RadialBetaIntegral" -> ToString[canonical[radial], InputForm], "FeynmanParameterBetaIntegral"
         -> ToString[canonical[beta], InputForm], "GammaDerivationMatches" -> TrueQ[FullSimplify[derived
         / exact, Assumptions -> 2/3 < eps < 1 && x > 0] === 1], "TadpoleDerivationMatches" -> TrueQ[
        FullSimplify[tadDerived / FourLoop`ThreeLoopEDMMasters`TadpoleExact[x, eps], Assumptions ->
         eps > 1 && x > 0] === 1], "TadpoleMomentumChangeDeterminant" -> Det[{{1, 0, 0}, {1, 1, 0},
         {1, 1, 1}}], "BasketballMomentumChangeDeterminant" -> Det[{{0, 0, 1}, {0, -1, -1}, {1, 1,
        0}}], "PublishedPole3Matches" -> TrueQ[Simplify[SeriesCoefficient[seriesE, {eps, 0, -3}] -
        1/3] === 0], "PublishedPole2Matches" -> TrueQ[Simplify[SeriesCoefficient[seriesE, {eps, 0,
        -2}] - (7/6 - L)] === 0], "PublishedPole1Matches" -> TrueQ[Simplify[SeriesCoefficient[seriesE,
         {eps, 0, -1}] - (25/12 + Pi^2 / 12 - 7 L / 2 + 3 L^2 / 2)] === 0], "PublishedBareFiniteMatches"
         -> TrueQ[Simplify[SeriesCoefficient[seriesE, {eps, 0, 0}] - eBareFinite] === 0], "WickTadpoleProduct"
         -> ToString[I^3 (-1) ^ 3, InputForm], "WickBasketball" -> ToString[I^3 (-1) ^ 4, InputForm
        ]|>;
    record = <|"Version" -> $Version, "Definitions" -> FourLoop`ThreeLoopEDMMasters`MasterIndices[
        ], "EuclideanMeasure" -> "per loop d^D k/Pi^(D/2); D=4-2eps", "PhysicalMeasureConversion" ->
         "muR^(6eps)/(4Pi)^(3D/2) times Euclidean normalized integral times i^3*(-1)^Total[indices]",
         "MSbarLaurentNormalization" -> "x^(dimension) Exp[3EulerGamma eps] Exp[-3eps L], L=Log[x/Q^2], Q^2=4Pi Exp[-EulerGamma]muR^2",
         "ConvergentDomainOfDerivation" -> "2<D<8/3, equivalently 2/3<eps<1; then meromorphic analytic continuation",
         "ExactBasketball" -> ToString[canonical[exact], InputForm], "SeriesBasketball" -> ToString[
        canonical[seriesE], InputForm], "SeriesTadpoleProduct" -> ToString[canonical[seriesT], InputForm
        ], "Checks" -> checks, "LiteratureCheck" -> "https://arxiv.org/pdf/1610.07720v3; independent Gamma result compared only after derivation"
        |>;

    (* Exports: computed records *)

    Put[<|"Basketball" -> canonical[exact], "SeriesBasketball" -> canonical[seriesE], "SeriesTadpoleProduct"
         -> canonical[seriesT], "Checks" -> checks|>, FileNameJoin[{out, "master_integrals.wl"}]];
    Export[FileNameJoin[{out, "master_integrals_checks.json"}], record, "RawJSON"];
    Print[checks];
    If[!And @@ Select[Values[checks], BooleanQ],
        Exit[2]
    ];
];
