(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Independently construct six two-loop propagator total derivatives,
   then audit the solved rules at representative actual positive powers. *)

ClearAll["Global`*"];

piRoot = Nest[DirectoryName, $InputFileName, 4];
piOut = FileNameJoin[{piRoot, "numer_out",
     "four_loop_sp_edm", "bmhv"}];

piVendor = FileNameJoin[{piRoot, "script", "three_loop_tau_edm", "vendor", "rnlg-LiteRed2-f029531",
     "Source", "LiteRed2026.m"}];

Global`$LiteRedToDo = False;

(* Imports: packages and retained inputs *)

Get[piVendor];

(* Calculation *)

Global`$LiteRedToDo = False;

SetDim[d];
Declare[{l, k, K}, Vector, {d}, Number];
sp[K] = 1;

piBasis = FileNameJoin[{piOut, "trace_33_pblock_basis", "hv33Prop"}];

(* Imports: packages and retained inputs *)

Get[piBasis];
ExecuteDefinitions[
    hv33Prop];

(* Calculation *)

piZ = Array[z, 5];
piN = Array[n, 5];

piVectors = {{0, 1, 0}, {0, 1, -1}, {1, 0, 0}, {1, 0, 1}, {1, 1, 0}};

piSPMatrix = {{piZ[[3]], (piZ[[5]] - piZ[[3]] - piZ[[1]]) / 2, (piZ[[4]] - piZ[[3]] - 1) /
    2}, {(piZ[[5]] - piZ[[3]] - piZ[[1]]) / 2, piZ[[1]], (piZ[[1]] + 1 - piZ[[2]]) / 2}, {(piZ[[
    4]] - piZ[[3]] - 1) / 2, (piZ[[1]] + 1 - piZ[[2]]) / 2, 1}};

piIntegral[indices_] :=
    Apply[j, Prepend[indices, hv33Prop]];

piIdentities =
    Flatten[
        Table[
            d KroneckerDelta[i, jj] piIntegral[piN] -
                Total[
                    Table[
                        With[{gradient = Expand[2 piVectors[[t, i]] (piSPMatrix . piVectors
                            [[t]])[[jj]]]},
                            piN[[t]] ((gradient /. Thread[piZ -> 0]) piIntegral[piN + UnitVector[
                                5, t]] + Sum[Coefficient[gradient, piZ[[s]]] piIntegral[piN + UnitVector[5, t] - UnitVector[
                                5, s]], {s, 5}])
                        ],
                        {t, 5}
                    ]
                ],
            {i, 2},
            {jj, 3}
        ]
    ];

piSeeds = {{1, 1, 1, 1, 1}, {2, 1, 2, 1, 1}, {1, 2, 1, 2, 2}};

piMatches = Flatten[Table[Together[IBPReduce[identity /. Thread[piN -> seed]]] === 0, {seed,
     piSeeds}, {identity, piIdentities}]];

piChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "CleanNoFeynCalcKernel"
    -> !MemberQ[$Packages, "FeynCalc`"], "SixIndependentlyConstructedTotalDerivatives" -> Length[
    piIdentities] === 6, "All18PositivePowerTotalDerivativeReductionsZero" -> Length[piMatches]
     === 18 && And @@ piMatches|>;

piData = <|"Scope" -> "Independent total-derivative validation of solved five-coordinate propagator IBP rules",
     "PositiveIndexSeeds" -> piSeeds, "Indices" -> piN, "IndependentIBPLeftHandSidesEqualZero"
    -> piIdentities, "All18ReductionMatches" -> piMatches, "Checks" -> piChecks|>;

piResultPath = FileNameJoin[{piOut, "trace_pblock_ibp_identities.wl"}];

(* Exports: computed records *)

Put[piData, piResultPath
    ];

Export[FileNameJoin[{piOut, "trace_pblock_ibp_identity_checks.json"}], <|"AllPassed" -> And
     @@ Values[piChecks], "Checks" -> piChecks  |>, "RawJSON"];

Print["Independent p-block IBPs ", Count[piMatches, True], "/", Length[piMatches]];

If[!And @@ Values[piChecks],
    Exit[3]
];
