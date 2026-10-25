(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Massive-minus-massless H1 audit. This file first checks the UV degrees
   of the actual unintegrated, photon-Ward-collapsed Ehat matrix in every
   h-soft linear-combination subspace. No integer-index IBP is reused. *)

ClearAll["Global`*"];

mrRoot = Nest[DirectoryName, $InputFileName, 4];

mrOut = FileNameJoin[{mrRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

mrInput = FileNameJoin[{mrOut, "trace_ehat_scalar_results.wl"}];

(* Imports: packages and retained inputs *)

mrData = Get[mrInput];

(* Calculation *)

mrGram = {{ll, xl, yl}, {xl, xx, xy}, {yl, xy, yy}};

mrHS[a_, b_] :=
    hs[Sequence @@ Sort[{a, b}]];

mrGS[i_, j_] :=
    gs[Sequence @@ Sort[{i, j}]];

mrScaleRules[basis_List] /;
Length[basis] === 3 :=
    Flatten[Table[mrGram[[i, j]] -> R^2 mrHS[i, j], {i, 3}, {j, i, 3}]];

mrScaleRules[basis_List] :=
    Module[{d = Length[basis], bb = Transpose[basis]},
        Flatten[Table[mrGram[[i, j]] -> R^2 Sum[bb[[i, a]] bb[[j, b]] mrHS[a, b], {a, d}, {
            b, d}] + R Sum[bb[[i, a]] cs[a, j] + bb[[j, a]] cs[a, i], {a, d}] + mrGS[i, j], {i, 3}, {j,
             i, 3}]]
    ];

mrDegree[expr_, basis_List] :=
    Module[{rat, n, d, rule},
        rat = Together[expr];
        rule = mrScaleRules[basis];
        n = Expand[Numerator[rat] /. rule];
        d = Expand[Denominator[rat] /. rule];
        {Exponent[n, R], Exponent[d, R], Exponent[n, R] - Exponent[d, R]}
    ];

mrRegions = {<|"ID" -> "TauOnlyHard", "HardBasis" -> {{1, 0, 0}}, "Soft" -> {"k1", "k2", "h=k1+k2"
    }|>, <|"ID" -> "BackToBackPhotonsTauEllSoft", "HardBasis" -> {{0, 1, -1}}, "Soft" -> {"ell",
     "h"}|>, <|"ID" -> "BackToBackPhotonsTauEllPlusK1Soft", "HardBasis" -> {{-1, 1, -1}}, "Soft"
     -> {"ell+k1", "h"}|>, <|"ID" -> "BackToBackPhotonsGenericTauRouting", "HardBasis" -> {{route,
     1, -1}}, "Soft" -> {"h"}, "GenericConditions" -> "route !=0,-1"|>, <|"ID" -> "TauAndBackToBackPhotonsIndependentHard",
     "HardBasis" -> {{1, 0, 0}, {0, 1, -1}}, "Soft" -> {"h"}|>};

mrUVRecords =
    Map[
        Function[row,
            Module[{degrees},
                degrees = Association @ Table[sector -> mrDegree[mrData["AveragedSectors"][
                    sector], row["HardBasis"]], {sector, {"Mass", "Momentum"}}];
                Print["MASSLESS_REDUCTION_UV ", row["ID"], " ", degrees];
                Join[row, <|"HardIntegrationDimensions" -> 4 Length[row["HardBasis"]], "ScalarDegrees"
                     -> degrees, "SuperficialDegreeMass" -> 4 Length[row["HardBasis"]] + degrees["Mass"][[3]],
                    "SuperficialDegreeMomentum" -> 4 Length[row["HardBasis"]] + degrees["Momentum"][[3]]|>]
            ]
        ],
        mrRegions
    ];

(* A denominator arrangement determines all exceptional linear-combination
   UV directions. Additional generic rank-one/rank-two subspaces have no
   soft denominator and cannot be worse than the all-hard power count. *)

mrLines = <|"k1" -> {0, 1, 0}, "k2" -> {0, 0, 1}, "h" -> {0, 1, 1}, "ell" -> {1, 0, 0}, "ell+k1"
     -> {1, 1, 0}, "ell+h" -> {1, 1, 1}|>;

mrCanonicalBasis[rows_List] :=
    DeleteCases[RowReduce[rows], {0, 0, 0}];

mrCandidateBases = DeleteDuplicates[Join[{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}, (mrCanonicalBasis[
    NullSpace[#]]& /@ Subsets[Values[mrLines], {1, 2}])]];

mrCandidateBases =
    Select[
        mrCandidateBases,
        Function[basis,
            Length[basis] > 0 && !TrueQ[And @@ (Dot[{0, 1, 1}, #] === 0& /@ basis)]
        ]
    ];

mrHHardRecords =
    MapIndexed[
        Function[{basis, pos},
            Module[{degrees, soft},
                degrees = Association @ Table[sector -> mrDegree[mrData["AveragedSectors"][
                    sector], basis], {sector, {"Mass", "Momentum"}}];
                soft =
                    Keys[
                        Select[
                            mrLines,
                            Function[line,
                                And @@ (Dot[line, #] === 0& /@ basis)
                            ]
                        ]
                    ];
                Print["MASSLESS_REDUCTION_HHARD ", First[pos], "/", Length[mrCandidateBases
                    ], " soft=", soft, " ", degrees];
                <|"HardBasis" -> basis, "SoftDenominatorMomenta" -> soft, "HardIntegrationDimensions"
                     -> 4 Length[basis], "ScalarDegrees" -> degrees, "SuperficialDegreeMass" -> 4 Length[basis]
                     + degrees["Mass"][[3]], "SuperficialDegreeMomentum" -> 4 Length[basis] + degrees["Momentum"
                    ][[3]], "MassiveMinusMasslessDegreeMass" -> 4 Length[basis] + degrees["Mass"][[3]] - 2, "MassiveMinusMasslessDegreeMomentum"
                     -> 4 Length[basis] + degrees["Momentum"][[3]] - 2|>
            ]
        ],
        mrCandidateBases
    ];

mrResult = <|
     "UVRecords" -> mrUVRecords, "HHardUVRecords" -> mrHHardRecords,   "CompleteMasslessReplacementProof" -> False, "CompleteFourLoopMatching"
     -> False|>;

(* Exports: computed records *)

Put[mrResult, FileNameJoin[{mrOut, "evan13_massless_reduction.wl"}]];
