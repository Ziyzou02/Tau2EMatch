(* Imports and exports are marked at their execution points; no statement is reordered. *)

(* Imports: packages and retained inputs *)

(* Exact common-radial integration of the corrected BMHV Gamma15 kernel.
   H1 MS subtraction is included before epsilon expansion. Remaining
   angular/mixed-hard forests are NOT assumed finite or set to zero. *)

ClearAll["Global`*"];

(* Calculation *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["BMHV"];

FCClearScalarProducts[];

(* Calculation *)

r13Root = Nest[DirectoryName, $InputFileName, 4];

r13Out = FileNameJoin[{r13Root, "numer_out", "four_loop_sp_edm", "bmhv"}];

r13Input = FileNameJoin[{r13Out, "trace_evan13_audit_results.wl"}];

(* Imports: packages and retained inputs *)

r13Data = Get[r13Input];

(* Calculation *)

r13Euclidean = {xx -> -v, yy -> -v ratio, zz -> -v Sqrt[ratio] angle};

r13Shapes = {};
r13Homogeneity = {};

Do[
    r13NN = Together[row["AveragedLinearNumerator"] / I];
    r13DD = Together[row["AveragedLinearDenominator"] / I];
    If[!FreeQ[Denominator[r13NN] Denominator[r13DD], M],
        Print["Unexpected mass denominator"];
        Exit[4]
    ];
    r13NM = Together[Coefficient[Numerator[r13NN], M, 2] / Denominator[r13NN]];
    r13N0 = Together[r13NN /. M -> 0];
    r13DM = Together[Coefficient[Numerator[r13DD], M, 2] / Denominator[r13DD]];
    r13D0 = Together[r13DD /. M -> 0];
    r13NMV = Together[r13NM /. r13Euclidean];
    r13N0V = Together[r13N0 /. r13Euclidean];
    r13DMV = Together[r13DM /. r13Euclidean];
    r13D0V = Together[r13D0 /. r13Euclidean];
    r13NMShape = r13NMV /. v -> 1;
    r13N0Shape = r13N0V /. v -> 1;
    r13DMShape = r13DMV /. v -> 1;
    r13D0Shape = r13D0V /. v -> 1;
    AppendTo[r13Homogeneity, <|"OtherOrder" -> row["OtherOrder"], "MassSplitNumerator" -> Together[
        r13NN - M^2 r13NM - r13N0] === 0, "MassSplitDenominator" -> Together[r13DD - M^2 r13DM - r13D0
        ] === 0, "NM_vMinus3" -> Together[r13NMV - r13NMShape / v^3] === 0, "N0_vMinus2" -> Together[
        r13N0V - r13N0Shape / v^2] === 0, "DM_vMinus2" -> Together[r13DMV - r13DMShape / v^2] === 0,
         "D0_vMinus1" -> Together[r13D0V - r13D0Shape / v] === 0|>];
    r13Q = Expand[((row["TriangleDelta"] /. M -> 1) /. r13Euclidean) - 1] / v;
    AppendTo[r13Shapes, <|"OtherOrder" -> row["OtherOrder"], "TriangleQ" -> Expand[r13Q], "NumeratorMassSquaredShape"
         -> r13NMShape, "NumeratorMasslessShape" -> r13N0Shape, "DenominatorMassSquaredShape" -> r13DMShape,
         "DenominatorMasslessShape" -> r13D0Shape|>],
    {row, r13Data["Records"]}
];

(* Derive the two-denominator radial integral by v=t/[Q(1-t)]. *)

r13Sub = t / (Q (1 - t));

r13LHS = r13Sub ^ (aa - 1) / (1 + Q r13Sub) ^ bb / (1 + HH r13Sub) ^ eps D[r13Sub, t];

r13RHS = Q ^ (-aa) t ^ (aa - 1) (1 - t) ^ (bb + eps - aa - 1) (1 - (1 - HH / Q) t) ^ (-eps);

r13SubstitutionCheck = TrueQ[FullSimplify[r13LHS / r13RHS - 1, Assumptions -> 0 < t < 1 &&
    Q > 0 && HH > 0 && Element[{aa, bb, eps}, Reals]] === 0];

r13EulerSeriesChecks = Table[TrueQ[FullSimplify[Beta[aa + n, cc] / Beta[aa, cc] - Pochhammer[
    aa, n] / Pochhammer[aa + cc, n], Assumptions -> aa > 0 && cc > 0] === 0], {n, 0, 6}];

(* The explicit product prevents a balanced WL newline from truncating
   the hypergeometric function, a failure audited in the first mapping. *)

r13BareRadial[ar_, br_, qr_, hr_] :=
    qr ^ (-ar) Beta[ar, br + eps - ar] * Hypergeometric2F1[eps, ar, br + eps, 1 - hr / qr];

r13LocalRadial[ar_, br_, qr_] :=
    qr ^ (-ar) Beta[ar, br - ar];

r13H1Pref = Exp[EulerGamma eps] Gamma[eps] Exp[eps Lmu];

r13RenRadial[ar_, br_, qr_, wr_] :=
    -2 r13H1Pref Inactive[Integrate][u (1 - u) r13BareRadial[ar, br, qr, wr u (1 - u)], {u,
         0, 1}] + r13LocalRadial[ar, br, qr] / (3 eps);

r13HGFirstOrderChecks = Flatten[Table[TrueQ[FullSimplify[Limit[Pochhammer[eps, j] Pochhammer[
    n - 2 eps, j] / (Factorial[j] Pochhammer[n + 2 eps, j] eps), eps -> 0] - 1 / j] === 0], {n,
     {2, 3}}, {j, 1, 7}]];

r13WeightedLogU = Integrate[u (1 - u) Log[u (1 - u)], {u, 0, 1}];

r13PrimitiveLaurent =
    Table[
        r13UHGApprox = 1/6 + eps (5/18 - (Log[w] - Log[Q]) / 6);
        r13RawApprox = Q ^ (-n + 2 eps) (-2 r13H1Pref Beta[n - 2 eps, 4 eps] r13UHGApprox +
             Beta[n - 2 eps, 3 eps] / (3 eps));
        r13PoleSeries = FullSimplify[Normal[Series[FunctionExpand[r13RawApprox], {eps, 0, -
            1}]], Assumptions -> Q > 0 && w > 0 && Element[Lmu, Reals]];
        r13PoleExpected = Q ^ (-n) (1 / (36 eps^2) + (3 Log[w] - Log[Q] - 3 Lmu - 5) / (36
            eps));
        <|"MasslessRadialPower" -> n, "PoleSeries" -> r13PoleSeries, "ExpectedPoleSeries" ->
             r13PoleExpected, "Passed" -> TrueQ[FullSimplify[r13PoleSeries - r13PoleExpected, Assumptions
             -> Q > 0 && w > 0 && Element[Lmu, Reals]] === 0]|>,
        {n, {2, 3}}
    ];

r13Omega = 1 / (Sqrt[Pi] Gamma[D / 2] Gamma[(D - 1) / 2]);

r13OuterPref = Exp[2 EulerGamma eps] Exp[2 eps Lmu] r13Omega;

r13TauPref = Exp[EulerGamma eps] Exp[eps Lmu] Gamma[2 + eps];

r13W = 1 + ratio + 2 Sqrt[ratio] angle;

r13IntegratedRadialRecords =
    Map[
        Function[row,
            With[{qr = row["TriangleQ"]},
                <|"OtherOrder" -> row["OtherOrder"], "TriangleQ" -> qr, "CommonRadialIntegratedShape"
                     -> row["NumeratorMassSquaredShape"] r13RenRadial[1 - 2 eps, 2 + eps, qr, r13W] + row["NumeratorMasslessShape"
                    ] r13RenRadial[2 - 2 eps, 2 + eps, qr, r13W] + (2 + eps) (row["DenominatorMassSquaredShape"
                    ] r13RenRadial[2 - 2 eps, 3 + eps, qr, r13W] + row["DenominatorMasslessShape"] r13RenRadial[
                    3 - 2 eps, 3 + eps, qr, r13W])|>
            ]
        ],
        r13Shapes
    ];

r13Checks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"],  "AllEightCommonRadiusHomogeneities" -> And @@ Flatten[Values[KeyDrop[
    #, "OtherOrder"]]& /@ r13Homogeneity], "RadialSubstitutionExact" -> r13SubstitutionCheck, "SevenEulerHypergeometricSeriesCoefficients"
     -> And @@ r13EulerSeriesChecks, "StoredBareRadialContainsHypergeometric" -> !FreeQ[r13BareRadial[
    aa, bb, Q, HH], Hypergeometric2F1], "FourteenFirstEpsilonHypergeometricCoefficients" -> And
     @@ r13HGFirstOrderChecks, "WeightedH1LogMoment" -> TrueQ[r13WeightedLogU === -5/18], "BothMasslessRadialLaurentPoleSeries"
     -> And @@ Lookup[r13PrimitiveLaurent, "Passed"], "D4AngularMeasureMatchesTwoOverPi" -> TrueQ[
    FullSimplify[r13Omega /. D -> 4] === 2 / Pi]|>;

r13Result = <|"Scope" -> "Actual all-epsilon common-radial integral of the massive Gamma15 tensor with H1 weighted-bubble MS subtraction; remaining mixed-hard/angular forests are uncomputed",
     "UnitMassConvention" -> "M=1 after extracting P4; Lmu=log(mu^2/M^2); Euclidean k1²=v,k2²=v*ratio,k1.k2=v sqrt(ratio)angle",
     "DRelation" -> HoldForm[D == 4 - 2 eps], "HomogeneityChecks" -> r13Homogeneity, "Shapes" ->
     r13Shapes, "BareRadialHypergeometric" -> r13BareRadial[aa, bb, Q, HH], "LocalCountertermRadial"
     -> r13LocalRadial[aa, bb, Q], "SubloopRenormalizedRadial" -> r13RenRadial[aa, bb, Q, w], "MasslessRadialPrimitivePoleSeries"
     -> r13PrimitiveLaurent, "RadialIntegratedRecords" -> r13IntegratedRadialRecords, "OuterAngularMeasurePrefactor"
     -> r13OuterPref, "TauSubloopPrefactor" -> r13TauPref, "RemainingDomainAndMeasure" -> HoldForm[
    Integrate[ratio ^ (D / 2 - 1) (1 - angle^2) ^ ((D - 3) / 2) radialShape, {ratio, 0, Infinity
    }, {angle, -1, 1}, {A, 0, 1}, {B, 0, A}]], "PhysicalPort3Normalization" -> 1/64, "SourcePorts"
     -> "All3 source ports related only after complete photon relabelling and integration; multiplyintegratedport3 by3",
     "PrimitiveDoublePoleWarning" -> "The renormalized H1 radial kernel still has a double pole. Finite matching needs the exact D-dependent projected tensor, H1 epsilon terms and all mixed-hard forest subtractions; its D4 slope alone is insufficient.",
     "CompleteEvanescent13FiniteFeedback" -> False, "CompleteFourLoopMatching" -> False, "Checks"
     -> r13Checks, "AllPassed" -> And @@ Values[r13Checks]|>;

(* Exports: computed records *)

Put[r13Result, FileNameJoin[{r13Out, "evan13_radial.wl"}]];

Export[FileNameJoin[{r13Out, "evan13_radial_checks.json"}], <|"Scope" -> r13Result["Scope"],
     "Checks" -> r13Checks, "AllPassed" -> And @@ Values[r13Checks],    "WolframVersion" -> $Version, "FeynCalcVersion"
     -> $FeynCalcVersion, "CompleteFourLoopMatching" -> False, "CompleteEvanescent13FiniteFeedback"
     -> False|>, "RawJSON"];

Print["EVAN13_RADIAL_CHECKS=", r13Checks];

Print["EVAN13_RADIAL_POLES=", r13PrimitiveLaurent];

If[!TrueQ[And @@ Values[r13Checks]],
    Exit[2]
];
