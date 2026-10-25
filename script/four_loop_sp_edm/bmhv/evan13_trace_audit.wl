(* Imports and exports are marked at their execution points; no statement is reordered. *)

(* Imports: packages and retained inputs *)

(* Independent ordinary-electron blade audit and exact D-orientation average
   of the corrected BMHV rank1/rank5 tau-subloop sewing. No radial integral
   or finite four-loop physical coefficient is inferred from a bare slope. *)

ClearAll["Global`*"];

(* Calculation *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["BMHV"];

FCClearScalarProducts[];

(* Calculation *)

eaRoot = DirectoryName[DirectoryName[DirectoryName[DirectoryName[$InputFileName]]]];

eaOut = FileNameJoin[{eaRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

eaInput = FileNameJoin[{eaOut, "evan13_projected.wl"}];

eaRotationInput = FileNameJoin[{eaOut, "projector_rotations.wl"}];

eaSource = FileNameJoin[{eaRoot, "script", "four_loop_sp_edm", "bmhv", "evanescent_13.wl"}];

(* Imports: packages and retained inputs *)

eaData = Get[eaInput];
eaRotations = Get[eaRotationInput];

(* Calculation *)

eaMoments = Association[ToString[#["BarredGramPowersXX_XY_YY"], InputForm] -> (#["Average"]
     /. {x -> xx, y -> yy, z -> zz})& /@ eaRotations["TwoMomentumGramMomentsThroughDegreeThree"
    ]];

eaHatRules = {Pair[Momentum[k1, D - 4], Momentum[k1, D - 4]] -> xx - xb, Pair[Momentum[k2,
    D - 4], Momentum[k2, D - 4]] -> yy - yb, Pair[Momentum[k1, D - 4], Momentum[k2, D - 4]] ->
    zz - zb, Pair[Momentum[k2, D - 4], Momentum[k1, D - 4]] -> zz - zb};

eaAverage[expr_] :=
    Module[{rational, numerator, denominator, monomials},
        rational = Together[expr /. eaHatRules];
        If[!FreeQ[rational, Pair | Momentum | LorentzIndex | DiracGamma],
            Print["Uncontracted tensor in corrected evan13 projection."];
            Abort[]
        ];
        {numerator, denominator} = {Numerator[rational], Denominator[rational]};
        If[!FreeQ[denominator, xb | yb | zb],
            Print["Barred Gram denominator unsupported."];
            Abort[]
        ];
        monomials = CoefficientRules[numerator, {xb, zb, yb}];
        If[!And @@ (KeyExistsQ[eaMoments, ToString[First[#], InputForm]]& /@ monomials),
            Print["Orientation degree exceeds3."];
            Abort[]
        ];
        <|"FullyScalar" -> True, "MaximumBarGramDegree" -> Max[Total /@ (First /@ monomials
            )], "LiteralD4Zero" -> Together[rational /. {D -> 4, xb -> xx, yb -> yy, zb -> zz}] === 0,
            "Average" -> Together[Total[Last[#] eaMoments[ToString[First[#], InputForm]]& /@ monomials]
             / denominator]|>
    ];

eaRecords =
    Map[
        Function[record,
            Module[{n, den, expectedDelta},
                n = eaAverage[record["ProjectedLinearNumerator"]];
                den = eaAverage[record["ProjectedLinearDenominator"]];
                expectedDelta =
                    If[record["OtherOrder"] === {1, 2},
                        M^2 - A (1 - A) xx - B (1 - B) yy - 2 B (1 - A) zz,
                        M^2 - A (1 - A) yy - B (1 - B) xx - 2 B (1 - A) zz
                    ];
                <|"OtherOrder" -> record["OtherOrder"], "TriangleDelta" -> record["TriangleDelta"
                    ], "RoutedTriangleDeltaIndependentCheck" -> Together[record["TriangleDelta"] - expectedDelta
                    ] === 0, "NumeratorAudit" -> n, "DenominatorAudit" -> den, "AveragedLinearNumerator" -> n["Average"
                    ], "AveragedLinearDenominator" -> den["Average"], "D4SlopeLinearNumerator" -> Together[Limit[
                    n["Average"] / (D - 4), D -> 4]], "D4SlopeLinearDenominator" -> Together[Limit[den["Average"
                    ] / (D - 4), D -> 4]]|>
            ]
        ],
        eaData["Records"]
    ];

SPD[k1, k1] = xx;
SPD[k2, k2] = yy;
SPD[k1, k2] = zz;

eaMom = {k1, k2, -k1 - k2};
eaNu = {"nu1", "nu2", "nu3"};

eaSp[a_, b_] :=
    ExpandScalarProduct[SPD[a, b]];

eaElectron[order_List] :=
    Module[{h1, h2, d1, d2, g1, g2, g3, w0},
        h1 = -eaMom[[order[[1]]]];
        h2 = -eaMom[[order[[1]]]] - eaMom[[order[[2]]]];
        {d1, d2} = eaSp[#, #]& /@ {h1, h2};
        {g1, g2, g3} = GAD /@ eaNu[[order]];
        w0 = g3 . GSD[h2] . g2 . GSD[h1] . g1;
        <|"Mass" -> (g3 . g2 . GSD[h1] . g1 + g3 . GSD[h2] . g2 . g1) / (d1 d2), "Momentum"
             -> (g3 . GS[p] . g2 . GSD[h1] . g1 + g3 . GSD[h2] . g2 . GS[p] . g1) / (d1 d2) - 2 w0 (ExpandScalarProduct[
            SP[h1, p]] / d1 + ExpandScalarProduct[SP[h2, p]] / d2) / (d1 d2)|>
    ];

eaTag[tag_] :=
    Switch[tag,
        "b",
            LorentzIndex["nu1", D],
        "c",
            LorentzIndex["nu2", D],
        "mu",
            LorentzIndex["nu3", D],
        "K1",
            Momentum[k1, D],
        "K2",
            Momentum[k2, D],
        "P",
            Momentum[p]
    ];

eaSigma = I / 2 (GA["projC"] . GA["projD"] - GA["projD"] . GA["projC"]);

eaBasis = <|"Mass" -> eaSigma, "Momentum" -> eaSigma . GA["physicalP"] + GA["physicalP"] .
    eaSigma|>;

eaNorm = <|"Mass" -> 192, "Momentum" -> 1536|>;

eaBladeTrace[terms_, sector_] :=
    Module[{cols, multiplier, result},
        cols =
            LorentzIndex /@
                If[sector === "Mass",
                    {"projC", "projD"},
                    {"projC", "projD", "physicalP"}
                ];
        multiplier =
            If[sector === "Mass",
                -4 I / 192,
                -8 I / 1536
            ];
        result =
            Total[
                Map[
                    Function[term,
                        multiplier (term[[2]] /. e13MetricTag[a_, b_] :> Pair[eaTag[a], eaTag[
                            b]]) Det[Outer[Pair, eaTag /@ term[[1]], cols]]
                    ],
                    terms
                ]
            ];
        If[sector === "Momentum",
            result = result /. Momentum[p] -> LorentzIndex["physicalP"]
        ];
        result
    ];

eaElectronRecords =
    Flatten[
        Table[
            With[{order = record["Order"]},
                Table[
                    eaLight = FCI[DiracGammaExpand[ExpandScalarProduct[eaElectron[order][sector
                        ]]]];
                    If[sector === "Momentum",
                        eaLight = eaLight /. Momentum[p] -> LorentzIndex["physicalP"]
                    ];
                    eaFC = DiracSimplify[DiracTrace[eaLight . eaBasis[sector], DiracTraceEvaluate
                         -> True]] / eaNorm[sector];
                    eaChevalley = eaBladeTrace[record[sector], sector];
                    <|"Order" -> order, "Sector" -> sector, "DifferenceZero" -> Together[Contract[
                        ExpandScalarProduct[Expand[eaFC - eaChevalley]]]] === 0|>,
                    {sector, {"Mass", "Momentum"}}
                ]
            ],
            {record, eaData["ElectronGradeRecords"]}
        ],
        1
    ];

eaChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "BMHVSelected" -> FCGetDiracGammaScheme[
    ] === "BMHV",  "BothRoutedTriangleDeltasVerifiedIndependently"
     -> And @@ (#["RoutedTriangleDeltaIndependentCheck"]& /@ eaRecords), "AllSixElectronOrdersAndBothJets"
     -> Length[eaElectronRecords] === 12, "AllTwelveElectronBladesMatchFeynCalc" -> And @@ (#["DifferenceZero"
    ]& /@ eaElectronRecords), "AllFourProjectedPolynomialsCompletelyScalar" -> And @@ Flatten[(
    {#["NumeratorAudit"]["FullyScalar"], #["DenominatorAudit"]["FullyScalar"]}& /@ eaRecords)],
     "AllFourLiteralD4LimitsZero" -> And @@ Flatten[({#["NumeratorAudit"]["LiteralD4Zero"], #["DenominatorAudit"
    ]["LiteralD4Zero"]}& /@ eaRecords)], "AllFourOrientationMomentsUseDegreeAtMostThree" -> Max[
    Flatten[({#["NumeratorAudit"]["MaximumBarGramDegree"], #["DenominatorAudit"]["MaximumBarGramDegree"
    ]}& /@ eaRecords)]] <= 3, "AllFourAveragedD4LimitsZero" -> And @@ Flatten[(Together[# /. D
    -> 4] === 0& /@ {#["AveragedLinearNumerator"], #["AveragedLinearDenominator"]})& /@ eaRecords
    ], "AllFourFiniteExactSlopesCalculated" -> FreeQ[eaRecords, Indeterminate | ComplexInfinity
     | DirectedInfinity]|>;

eaResult = <|
     "Records" -> eaRecords, "ElectronBladeChecks" -> eaElectronRecords, "Checks" -> eaChecks,
    "RoutingConvention" -> "Physical outgoing qe is already implemented through incoming measurement momentum -qe in the corrected tau-photon-order source; do not apply a second sign reversal.",
     "CompleteEvanescent13FiniteFeedback" -> False, "CompleteFourLoopMatching" -> False|>;

(* Exports: computed records *)

Put[eaResult, FileNameJoin[{eaOut, "trace_evan13_audit_results.wl"}]];

Export[FileNameJoin[{eaOut, "trace_evan13_audit_checks.json"}], <|"AllPassed" -> And @@ Values[
    eaChecks], "Checks" -> eaChecks,    "WolframVersion" -> $Version, "FeynCalcVersion" -> $FeynCalcVersion, "CompleteFourLoopMatching"
     -> False|>, "RawJSON"];

Print["Corrected BMHV evan13 independent audit: ", eaChecks];

If[!And @@ Values[eaChecks],
    Exit[2]
];
