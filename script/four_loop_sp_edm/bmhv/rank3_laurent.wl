(* Imports and exports are marked at their execution points; no statement is reordered. *)

(* Imports: packages and retained inputs *)

(* All-epsilon gamma5-free H2 subloops, in the normalized MSbar measure.
   Retain terms through eps to combine an evanescent trace with nested poles.
   Historical closed-trace prescriptions are not imported. *)

ClearAll["Global`*"];

(* Calculation *)

rlRoot = Nest[DirectoryName, $InputFileName, 4];

rlOut = FileNameJoin[{rlRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

rlInput = FileNameJoin[{rlRoot, "numer_out", "four_loop_sp_edm", "rank3_22_subloops.wl"}];

(* Imports: packages and retained inputs *)

rlData = Get[rlInput];

(* Calculation *)

rlRot = rlData["RotationalAverageNumerators"];
rlDeltas = rlData["ParameterDeltas"];

rlLoopFactor = 1 + eps^2 Zeta[2] / 2 - eps^3 Zeta[3] / 3;

rlRecords =
    MapThread[
        Function[{terms, delta},
            Map[
                Function[term,
                    Module[{u0, u, v, logScale, exact, expanded},
                        u = Coefficient[term[[2]], rr2] /. D -> 4 - 2 eps;
                        v = (term[[2]] /. rr2 -> 0) /. D -> 4 - 2 eps;
                        logScale = Log[muScale^2 / delta];
                        exact = Exp[EulerGamma eps] Gamma[1 + eps] muScale ^ (2 eps) * (2 (
                            1 - eps / 2) u delta ^ (-eps) / eps - v delta ^ (-1 - eps));
                        expanded = Normal[Series[rlLoopFactor * (1 + eps logScale + eps^2 logScale
                            ^2 / 2 + eps^3 logScale^3 / 6) * (2 (1 - eps / 2) u / eps - v / delta), {eps, 0, 1}]];
                        <|"Blade" -> term[[1]], "Delta" -> delta, "AllEpsilon" -> exact, "Pole"
                             -> Factor[Coefficient[expanded, eps, -1]], "Finite" -> Factor[Coefficient[expanded, eps, 0
                            ]], "EpsilonOne" -> Factor[Coefficient[expanded, eps, 1]], "QuadraticNumeratorD" -> Coefficient[
                            term[[2]], rr2], "RationalFiniteFromQuadratic" -> Factor[Coefficient[Normal[Series[2 (1 - eps
                             / 2) u / eps, {eps, 0, 0}]], eps, 0]]|>
                    ]
                ],
                terms
            ]
        ],
        {rlRot, rlDeltas}
    ];

rlCombinedPole = KeyValueMap[List, GroupBy[Flatten[rlRecords], #["Blade"]&, Total[#["Pole"]&
     /@ #]&]];

rlIntegratedPole = Map[{First[#], FullSimplify[Integrate[Last[#], {y, 0, 1}, {z, 0, 1 - y}]
    ]}&, rlCombinedPole];

rlRational = KeyValueMap[List, GroupBy[Flatten[rlRecords], #["Blade"]&, Total[#["RationalFiniteFromQuadratic"
    ]& /@ #]&]];

rlIntegratedRational = Map[{First[#], FullSimplify[Integrate[Last[#], {y, 0, 1}, {z, 0, 1 -
     y}]]}&, rlRational];

rlRationalNonzero = Select[rlIntegratedRational, Last[#] =!= 0&];

rlPoint = {M -> 2, sa -> -3, sb -> -5, kab -> 1, y -> 1/5, z -> 1/4, muScale -> 3, metricTag[
    "a", "ka"] -> 1, metricTag["a", "kb"] -> 2, metricTag["b", "ka"] -> 3, metricTag["b", "kb"]
     -> 4};

rlSeriesChecks =
    Map[
        Function[record,
            Module[{direct, reconstructed},
                direct = Normal[Series[record["AllEpsilon"] /. rlPoint, {eps, 0, 1}]];
                reconstructed = (record["Pole"] / eps + record["Finite"] + eps record["EpsilonOne"
                    ]) /. rlPoint;
                TrueQ[FullSimplify[direct - reconstructed] === 0]
            ]
        ],
        Flatten[rlRecords]
    ];

rlChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"],  "TwoPhotonOrdersAndEightBlades" -> Length[rlRecords] === 2 && Length[Flatten[rlRecords
    ]] === 8, "IntegratedProperSubloopPoleZero" -> And @@ (Last[#] === 0& /@ rlIntegratedPole),
     "RequiredFiniteRationalRetained" -> Sort[rlRationalNonzero] === Sort[{{{"a", "b", "ka"}, 2
    /3}, {{"a", "b", "kb"}, -2/3}}], "EightLaurentSeriesIndependentlyMatchGammaFunctions" -> And
     @@ rlSeriesChecks, "NormalizedMeasureHasNoFourPiOrEulerLinearTerm" -> FreeQ[Lookup[Flatten[
    rlRecords], "Finite"], EulerGamma], "NonzeroEpsilonOneCoefficientsRetained" -> !And @@ (TrueQ[
    #["EpsilonOne"] === 0]& /@ Flatten[rlRecords])|>;

rlResult = <|"Scope" -> "All-epsilon gamma5-free massive rank3 triangles in normalized MSbar measure; exact pole, finite and eps coefficients for nested BMHV forest calculations",
     "TriangleDomain" -> HoldForm[0 <= y <= 1 && 0 <= z <= 1 - y], "NormalizedLoopMeasure" -> "(exp(EulerGamma) muScale^2/(4pi))^eps dDk/(2pi)^D; i/(16pi2) stripped",
     "Records" -> rlRecords, "IntegratedPole" -> rlIntegratedPole, "IntegratedQuadraticRational"
     -> rlIntegratedRational, "ClosedGamma5ImportedFromOldStage" -> False, "NestedFourLoopForestComputed"
     -> False, "CompleteFourLoopMatching" -> False, "Checks" -> rlChecks|>;

rlResultPath = FileNameJoin[{rlOut, "rank3_laurent.wl"}];

(* Exports: computed records *)

Put[rlResult, rlResultPath];

Export[FileNameJoin[{rlOut, "rank3_laurent_checks.json"}], <|"AllPassed" -> And @@ Values[rlChecks
    ], "Checks" -> rlChecks  |>, "RawJSON"];

Print["Rank3 normalized Laurent checks: ", rlChecks];

If[!And @@ Values[rlChecks],
    Exit[2]
];
