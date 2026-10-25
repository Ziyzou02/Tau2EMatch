(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Exact global O(D) orientation moments for k1,k2,ell before tau integration. *)

ClearAll["Global`*"];

tmRoot = Nest[DirectoryName, $InputFileName, 4];

tmOut = FileNameJoin[{tmRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

tmInput = FileNameJoin[{tmOut, "projector_rotations.wl"}];

(* Imports: packages and retained inputs *)

tmData = Get[tmInput];

(* Calculation *)

tmABC = tmData["ThirdMomentCoefficients"] /. n -> 4;

tmA = tmData["RotationCoefficients"]["a"] /. n -> 4;

tmB = tmData["RotationCoefficients"]["b"] /. n -> 4;

tmMatchings[{}] = {{}};

tmMatchings[list_List] :=
    Flatten[Table[Prepend[#, {First[list], list[[j]]}]& /@ tmMatchings[Delete[Rest[list], j
         - 1]], {j, 2, Length[list]}], 1];

tmPairs6 = tmMatchings[Range[6]];
tmInternal = {{1, 2}, {3, 4}, {5, 6}};

tmClass[pairs_] :=
    Length[Intersection[Sort /@ pairs, tmInternal]];

tmSP[a_, b_] :=
    sp @@ Sort[{a, b}];

tmMoment[{}] = 1;

tmMoment[tags_List] /;
Length[tags] === 2 :=
    4 / D tmSP[tags[[1]], tags[[2]]];

tmMoment[tags_List] /;
Length[tags] === 4 :=
    tmA tmSP[tags[[1]], tags[[2]]] tmSP[tags[[3]], tags[[4]]] + tmB (tmSP[tags[[1]], tags[[
        3]]] tmSP[tags[[2]], tags[[4]]] + tmSP[tags[[1]], tags[[4]]] tmSP[tags[[2]], tags[[3]]]);

tmMoment[tags_List] /;
Length[tags] === 6 :=
    Total[
        Map[
            Function[pairs,
                tmABC[[First @ FirstPosition[{3, 1, 0}, tmClass[pairs]]]] * Times @@ (tmSP[
                    tags[[#[[1]]]], tags[[#[[2]]]]]& /@ pairs)
            ],
            tmPairs6
        ]
    ];

tmGramPairs = {{1, 1}, {1, 2}, {1, 3}, {2, 2}, {2, 3}, {3, 3}};

tmVars = {xx, xy, xl, yy, yl, ll};

tmRules = Thread[(sp @@ #& /@ tmGramPairs) -> tmVars];

tmPowers = Select[Tuples[Range[0, 3], 6], Total[#] <= 3&];

tmRecords =
    Map[
        Function[powers,
            With[{tags = Flatten[MapThread[ConstantArray, {tmGramPairs, powers}], 2]},
                <|"BarredGramPowers" -> powers, "Average" -> Factor[tmMoment[tags] /. tmRules
                    ]|>
            ]
        ],
        tmPowers
    ];

tmChecks =
    <|
        "NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"],
        "ExactOriginalMomentAuditPassed" -> And @@ Values[tmData["Checks"]],
        "AllEightyFourMomentsPresent" -> Length[tmRecords] === 84,
        "EveryLiteralD4Boundary" ->
            And @@
                Map[
                    Function[r,
                        Together[(r["Average"] /. D -> 4) - Times @@ MapThread[Power, {tmVars,
                             r["BarredGramPowers"]}]] === 0
                    ],
                    tmRecords
                ],
        "AllMomentsHaveFiniteD4Slope" ->
            And @@
                Map[
                    Function[r,
                        FreeQ[Limit[D[r["Average"], D], D -> 4], Indeterminate | ComplexInfinity
                             | DirectedInfinity]
                    ],
                    tmRecords
                ]
    |>;

tmResult = <|"MomentumOrdering" -> {"k1", "k2", "ell"}, "GramVariableOrdering" -> {"k1.k1",
     "k1.k2", "k1.ell", "k2.k2", "k2.ell", "ell.ell"}, "InvariantSymbols" -> tmVars, "MomentsThroughDegreeThree"
     -> tmRecords, "Checks" -> tmChecks, "NoLoopMomentumMadeFourDimensional" -> True, "CompleteFourLoopMatching"
     -> False|>;

tmResultPath = FileNameJoin[{tmOut, "three_momentum_rotations.wl"}];

(* Exports: computed records *)

Put[tmResult, tmResultPath
    ];

Export[FileNameJoin[{tmOut, "three_momentum_rotation_checks.json"}], <|"AllPassed" -> And @@
     Values[tmChecks], "Checks" -> tmChecks  |>, "RawJSON"];

Print["Three-momentum global rotation checks: ", tmChecks];

If[!And @@ Values[tmChecks],
    Exit[2]
];
