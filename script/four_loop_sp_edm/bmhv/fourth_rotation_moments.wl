(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Rank-eight O(D) projector moments; complements immutable degree<=3 data. *)

ClearAll["Global`*"];

frRoot = Nest[DirectoryName, $InputFileName, 4];

frOut = FileNameJoin[{frRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

frLowerPath = FileNameJoin[{frOut, "three_momentum_rotations.wl"}];

(* Imports: packages and retained inputs *)

frLower = Get[frLowerPath];

(* Calculation *)

frMatch[{}] = {{}};

frMatch[list_List] :=
    Flatten[Table[Prepend[#, {First[list], list[[j]]}]& /@ frMatch[Delete[Rest[list], j - 1
        ]], {j, 2, Length[list]}], 1];

frPairs = frMatch[Range[8]];
frInternal = Partition[Range[8], 2];

frComponents[pairs_, target_] :=
    ConnectedComponents[Graph[Range[8], UndirectedEdge @@@ Join[pairs, target]]];

frClass[pairs_] :=
    Reverse[Sort[Length[#] / 2& /@ frComponents[pairs, frInternal]]];

frPartitions = {{1, 1, 1, 1}, {2, 1, 1}, {2, 2}, {3, 1}, {4}};

frTargets = Table[SelectFirst[frPairs, frClass[#] === cl&], {cl, frPartitions}];

frMatrix = Table[Total[(D ^ Length[frComponents[#, target]]& /@ Select[frPairs, frClass[#]
    === cl&])], {target, frTargets}, {cl, frPartitions}];

frCoefficients = Factor /@ LinearSolve[frMatrix, n ^ Length[#]& /@ frPartitions];

frPhysicalCoefficients = frCoefficients /. n -> 4;

frSP[a_, b_] :=
    sp @@ Sort[{a, b}];

frMoment[tags_List] :=
    Total[
        Map[
            Function[pairs,
                frPhysicalCoefficients[[First @ FirstPosition[frPartitions, frClass[pairs]]
                    ]] * Times @@ (frSP[tags[[#[[1]]]], tags[[#[[2]]]]]& /@ pairs)
            ],
            frPairs
        ]
    ];

frGramPairs = {{1, 1}, {1, 2}, {1, 3}, {2, 2}, {2, 3}, {3, 3}};

frVars = {xx, xy, xl, yy, yl, ll};
frRules = Thread[(sp @@ #& /@ frGramPairs) -> frVars];

frPowers = Select[Tuples[Range[0, 4], 6], Total[#] === 4&];

frRecords =
    Map[
        Function[powers,
            With[{tags = Flatten[MapThread[ConstantArray, {frGramPairs, powers}], 2]},
                <|"BarredGramPowers" -> powers, "Average" -> Factor[frMoment[tags] /. frRules
                    ]|>
            ]
        ],
        frPowers
    ];

frSingle = Total[MapThread[Times, {frCoefficients, Count[frPairs, p_ /;
frClass[p] === #]&
    /@ frPartitions}]];

frChecks =
    <|
        "NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"],
        "LowerDegreeActualAuditPassed" -> And @@ Values[frLower["Checks"]],
        "All105RankEightPairings" -> Length[frPairs] === 105,
        "AllFiveTraceConstraints" -> And @@ (Together[#] === 0& /@ (frMatrix . frCoefficients
             - (n ^ Length[#]& /@ frPartitions))),
        "SingleVectorEighthMoment" -> Together[frSingle - n (n + 2) (n + 4) (n + 6) / (D (D
             + 2) (D + 4) (D + 6))] === 0,
        "All126QuarticGramMonomials" -> Length[frRecords] === 126,
        "EveryLiteralD4Boundary" ->
            And @@
                Map[
                    Function[r,
                        Together[(r["Average"] /. D -> 4) - Times @@ MapThread[Power, {frVars,
                             r["BarredGramPowers"]}]] === 0
                    ],
                    frRecords
                ],
        "EveryD4SlopeFinite" ->
            And @@
                Map[
                    Function[r,
                        FreeQ[Limit[D[r["Average"], D], D -> 4], Indeterminate | ComplexInfinity
                             | DirectedInfinity]
                    ],
                    frRecords
                ]
    |>;

frResult = <|"Scope" -> "Exact quartic global D-dimensional orientation moments; no integral or physical matching computed",
     "CycleClasses" -> frPartitions, "GeneralRankNProjectorCoefficients" -> frCoefficients, "GramVariableOrdering"
     -> frLower["GramVariableOrdering"], "InvariantSymbols" -> frVars, "DegreeFourMoments" -> frRecords,
     "LowerDegreeDataFile" -> frLowerPath, "Checks" -> frChecks|>;

frResultPath = FileNameJoin[{frOut, "fourth_rotation_moments.wl"}];

(* Exports: computed records *)

Put[frResult, frResultPath
    ];

Export[FileNameJoin[{frOut, "fourth_rotation_checks.json"}], <|"AllPassed" -> And @@ Values[
    frChecks], "Checks" -> frChecks  |>, "RawJSON"
    ];

Print["Fourth-order rotation checks: ", frChecks];

If[!And @@ Values[frChecks],
    Exit[2]
];
