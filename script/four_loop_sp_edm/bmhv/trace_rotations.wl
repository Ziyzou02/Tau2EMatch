(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Global D-dimensional orientation average of the actual barred rank3 sewing.
   Inputs are current-run symbolic outputs, not archived EDM coefficients. *)

ClearAll["Global`*"];

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["BMHV"];

FCClearScalarProducts[];

(* Calculation *)

trRoot = DirectoryName[DirectoryName[DirectoryName[DirectoryName[$InputFileName]]]];

trOut = FileNameJoin[{trRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

trProjectionPath = FileNameJoin[{trOut, "trace_projected33_expanded_reference.wl"}];

trRotationPath = FileNameJoin[{trOut, "projector_rotations.wl"}];

If[!FileExistsQ[trProjectionPath],
    Print["Actual projected33 output is required."];
    Exit[2]
];

(* Imports: packages and retained inputs *)

trProjection = Get[trProjectionPath];
trRotations = Get[trRotationPath];

(* Calculation *)

trAverageLookup = Association[Map[ToString[#["BarredGramPowersXX_XY_YY"], InputForm] -> #["Average"
    ]&, trRotations["TwoMomentumGramMomentsThroughDegreeThree"]]];

trAverage[expression_] :=
    Module[{rational, numerator, denominator, monomials},
        rational = Together[expression];
        numerator = Numerator[rational];
        denominator = Denominator[rational];
        If[!FreeQ[denominator, xb | yb | zb],
            Print["Barred Gram denominator invalidates polynomial orientation average."];
            Abort[]
        ];
        monomials = CoefficientRules[numerator, {xb, zb, yb}];
        If[!And @@ (KeyExistsQ[trAverageLookup, ToString[First[#], InputForm]]& /@ monomials
            ),
            Print["Missing orientation moment."];
            Abort[]
        ];
        Together[Total[(Last[#] trAverageLookup[ToString[First[#], InputForm]])& /@ monomials
            ] / denominator]
    ];

trAveragedSectors = Association[KeyValueMap[#1 -> trAverage[#2]&, trProjection["ProjectedCombinedSectors"
    ]]];

trAveragedTotal = Together[trAveragedSectors["Mass"] + 2 trAveragedSectors["Momentum"]];

trSlope = Together[Limit[trAveragedTotal / (D - 4), D -> 4]];

trWardRules = {av1 -> z av5 + y av6, av2 -> x av3 + z av4};

trWardSlope = Together[trSlope /. trWardRules];

trPhysicalOutgoingSlope = -trWardSlope;

(* Independent ordinary electron trace audit of all 12 retained blade records.
   The physical barred sigma and its momentum anticommutator select only
   Clifford grade2 and grade3, respectively; no gamma5 anticommutation enters. *)

SPD[k1, k1] = x;
SPD[k2, k2] = y;
SPD[k1, k2] = z;

trMom = {k1, k2, -k1 - k2};
trNu = {"nu1", "nu2", "nu3"};

trSp[a_, b_] :=
    ExpandScalarProduct[SPD[a, b]];

trElectron[order_List] :=
    Module[{h1, h2, d1, d2, g1, g2, g3, w0},
        h1 = -trMom[[order[[1]]]];
        h2 = -trMom[[order[[1]]]] - trMom[[order[[2]]]];
        {d1, d2} = trSp[#, #]& /@ {h1, h2};
        {g1, g2, g3} = GAD /@ trNu[[order]];
        w0 = g3 . GSD[h2] . g2 . GSD[h1] . g1;
        <|"Mass" -> (g3 . g2 . GSD[h1] . g1 + g3 . GSD[h2] . g2 . g1) / (d1 d2), "Momentum"
             -> (g3 . GS[p] . g2 . GSD[h1] . g1 + g3 . GSD[h2] . g2 . GS[p] . g1) / (d1 d2) - 2 w0 (ExpandScalarProduct[
            SP[h1, p]] / d1 + ExpandScalarProduct[SP[h2, p]] / d2) / (d1 d2)|>
    ];

trSigma = I / 2 (GA["physicalC"] . GA["physicalD"] - GA["physicalD"] . GA["physicalC"]);

trBasis = <|"Mass" -> trSigma, "Momentum" -> trSigma . GA["physicalP"] + GA["physicalP"] .
    trSigma|>;

trNorm = <|"Mass" -> 192, "Momentum" -> 1536|>;

trTag[tag_] :=
    Which[
        StringStartsQ[tag, "n"],
            LorentzIndex["nu" <> StringDrop[tag, 1], D],
        tag === "f1",
            Momentum[k1, D],
        tag === "f2",
            Momentum[k2, D],
        tag === "lightP",
            Momentum[p]
    ];

trBladeTrace[terms_List, sector_] :=
    Module[{cols, multiplier, expression},
        cols =
            LorentzIndex /@
                If[sector === "Mass",
                    {"physicalC", "physicalD"},
                    {"physicalC", "physicalD", "physicalP"}
                ];
        multiplier =
            If[sector === "Mass",
                -4 I / 192,
                -8 I / 1536
            ];
        expression =
            Total[
                Map[
                    Function[term,
                        multiplier (term[[2]] /. metricTag[a_, b_] :> Pair[trTag[a], trTag[
                            b]]) Det[Outer[Pair, trTag /@ term[[1]], cols]]
                    ],
                    terms
                ]
            ];
        If[sector === "Momentum",
            expression = expression /. Momentum[p] -> LorentzIndex["physicalP"]
        ];
        expression
    ];

trElectronChecks =
    Flatten[
        Table[
            With[{order = record["ElectronOrder"]},
                Table[
                    trLight = FCI[DiracGammaExpand[ExpandScalarProduct[trElectron[order][sector
                        ]]]];
                    If[sector === "Momentum",
                        trLight = trLight /. Momentum[p] -> LorentzIndex["physicalP"]
                    ];
                    trFeynCalc = DiracSimplify[DiracTrace[trLight . trBasis[sector], DiracTraceEvaluate
                         -> True]] / trNorm[sector];
                    trChevalley = trBladeTrace[record["ElectronProjectorSelectedBlades"][sector
                        ], sector];
                    trDifference = Together[Contract[ExpandScalarProduct[Expand[trFeynCalc
                        - trChevalley]]]];
                    <|"ElectronOrder" -> order, "Sector" -> sector, "DifferenceZero" -> trDifference
                         === 0|>,
                    {sector, {"Mass", "Momentum"}}
                ]
            ],
            {record, trProjection["Records"]}
        ],
        1
    ];

trChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "BMHVSelected" -> FCGetDiracGammaScheme[
    ] === "BMHV", "AllSixElectronOrders" -> Length[trProjection["Records"]] === 6, "AllTwelveElectronBladeTracesMatchFeynCalc"
     -> Length[trElectronChecks] === 12 && And @@ (#["DifferenceZero"]& /@ trElectronChecks), "CompletelyScalarProjection"
     -> FreeQ[trProjection["MassPlusTwiceMomentum"], Pair | Momentum | LorentzIndex | epsBar |
    DiracGamma], "BarredGramDegreeWithinCalculatedMoments" -> trProjection["MaximumBarGramDegree"
    ] <= 3, "LiteralFourDimensionalRank3Zero" -> trProjection["Literal4DLimitZero"], "DOrientationAverageFourDimensionalZero"
     -> Together[trAveragedTotal /. D -> 4] === 0, "FiniteExactEvanescentSlopeCalculated" -> FreeQ[
    trSlope, Indeterminate | DirectedInfinity | ComplexInfinity | Pair | Momentum | LorentzIndex
    ], "OrientationAverageSourceAudited" -> And @@ Values[trRotations["Checks"]]|>;

trResult = <|"Scope" -> "Actual leading massless all-hard rank3 BMHV contact projection and exact globalD orientation average; no UV radial integral or counterterm finitefeedback is included",
     "AveragedSectors" -> trAveragedSectors, "AveragedMassPlusTwiceMomentum" -> trAveragedTotal,
     "D4SlopePerRawWickContactIncomingSoftPhoton" -> trSlope, "WardReducedD4SlopeIncomingSoftPhoton"
     -> trWardSlope, "PhysicalOutgoingQeD4Slope" -> trPhysicalOutgoingSlope, "RoutingSign" -> "H2soft is computed with incoming soft photon qa=q; the physical measurement photon is outgoing qe=-qa. The complete linear projection changes sign. H2grade3 at qa=0 vanishes, so other electron/routing q jets cannot contribute to this isolated rank3 sector.",
     "SlopeNonzero" -> trWardSlope =!= 0, "ElectronBladeTraceCrossChecks" -> trElectronChecks,
    "Checks" -> trChecks, "UVSubtractionsComputed" -> False, "CompleteFourLoopMatching" -> False
    |>;

(* Exports: computed records *)

Put[trResult, FileNameJoin[{trOut, "trace_rotation_results.wl"}]];

Export[FileNameJoin[{trOut, "trace_rotation_checks.json"}], <|"AllPassed" -> And @@ Values[
    trChecks], "Checks" -> trChecks, "WolframVersion" -> $Version, "FeynCalcVersion" -> $FeynCalcVersion,
        "FullLeadingMatchingComputed"
    -> False|>, "RawJSON"];

Print["BMHV projected rank3 rotation: ", trChecks];

Print["BMHV exact rank3 Ward slope: ", trWardSlope];

If[!And @@ Values[trChecks],
    Exit[3]
];
