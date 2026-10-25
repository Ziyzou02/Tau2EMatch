(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Small independent algebra test of index-substitution versus determinants. *)

ClearAll["Global`*"];

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["BMHV"];

FCClearScalarProducts[];

(* Calculation *)

pbRoot = DirectoryName[DirectoryName[DirectoryName[DirectoryName[$InputFileName]]]];

pbSource = FileNameJoin[{pbRoot, "script", "four_loop_sp_edm", "bmhv", "projection_blades.wl"
    }];

(* Imports: packages and retained inputs *)

Get[pbSource];

(* Calculation *)

pbOut = FileNameJoin[{pbRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

pbTensor = FCI[FV[u, c] FV[v, d] - FV[v, c] FV[u, d]];

pbCases = {{"Mass", {Momentum[k1, D], Momentum[k2, D]}, 1}, {"Mass", {LorentzIndex[nu1, D],
     Momentum[k1, D]}, FCI[FVD[k2, nu1]]}, {"Momentum", {Momentum[k1, D], Momentum[k2, D], Momentum[
    p]}, 1}, {"Momentum", {LorentzIndex[nu1, D], Momentum[k1, D], Momentum[k2, D]}, FCI[SP[k1,
    p] FVD[k2, nu1]]}};

pbRecords =
    Map[
        Function[test,
            Module[{sector = test[[1]], rows = test[[2]], coefficient = test[[3]], fast, direct,
                 cols, multiplier},
                cols =
                    LorentzIndex /@
                        If[sector === "Mass",
                            {c, d},
                            {c, d, rho}
                        ];
                multiplier =
                    If[sector === "Mass",
                        -4 I / 192,
                        -8 I / 1536
                    ];
                direct = multiplier coefficient pbTensor Det[Outer[Pair, rows, cols]];
                If[sector === "Momentum",
                    direct = direct /. Momentum[p] -> LorentzIndex[rho]
                ];
                direct = Together[Contract[Expand[direct]]];
                fast = Together[FourLoop`BMHVBladeProjection`BarBladeProject[pbTensor, rows,
                     coefficient, sector, c, d, rho, p]];
                <|"Sector" -> sector, "Rows" -> ToString[rows, InputForm], "DifferenceZero"
                     -> Together[direct - fast] === 0|>
            ]
        ],
        pbCases
    ];

pbChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "BMHVSelected" -> FCGetDiracGammaScheme[
    ] === "BMHV", "AntisymmetricFreeIndexTensor" -> Together[pbTensor + (pbTensor /. {c -> d, d
     -> c})] === 0, "BothMassAndMomentumDeterminantsMatched" -> Length[pbRecords] === 4 && And
    @@ (#["DifferenceZero"]& /@ pbRecords)|>;

(* Exports: computed records *)

Export[FileNameJoin[{pbOut, "trace_projection_api_checks.json"}], <|"AllPassed" -> And @@ Values[
    pbChecks], "Checks" -> pbChecks, "Cases" -> pbRecords, "WolframVersion" -> $Version, "FeynCalcVersion"
     -> $FeynCalcVersion,  "NoFourLoopIntegralClaimedByAPITest" -> True|>, "RawJSON"];

Print["BMHV index-substitution projection API: ", pbChecks];

If[!And @@ Values[pbChecks],
    Exit[2]
];
