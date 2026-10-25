(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Imports: packages and retained inputs *)

(* Fresh three-placement trace and PV calculation. Export only this audit;
   preserve the historical amplitude, numerical and renormalization records. *)

ClearAll["Global`*"];

(* Calculation *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["NDR"];
FCClearScalarProducts[];

(* Calculation *)

dpRoot = Nest[DirectoryName, $InputFileName, 3];

dpOut = FileNameJoin[{dpRoot, "numer_out", "one_loop_tau_edm"}];


(* Imports: packages and retained inputs *)

dpRaw = Get[FileNameJoin[{dpOut, "qed_projected_integrands.wl"}]];

dpOld = Get[FileNameJoin[{dpOut, "qed_vertex_results.wl"}]];

dpRen = Get[FileNameJoin[{dpOut, "renormalized_result.wl"}]];

dpSelf = Get[FileNameJoin[{dpOut, "qed_self_energy_results.wl"}]];

dpInventory = Import[FileNameJoin[{dpOut, "diagram_inventory.json"}], "RawJSON"];

(* Calculation *)

SPD[rMinus, rMinus] = M^2;
SPD[rPlus, rPlus] = M^2;
SPD[rMinus, rPlus] = s / 2 - M^2;

dpPhoton = rMinus + rPlus;

dpDipole[index_, incoming_] :=
    I / 2 (GAD[index] . GSD[incoming] - GSD[incoming] . GAD[index]) . GA[5];

dpMinus = GSD[rMinus - ell] + M;
dpPlus = GSD[-rPlus - ell] + M;

dpWords = <|"QV-0" -> GAD[rho] . dpMinus . dpDipole[mu, dpPhoton] . dpPlus . GAD[rho], "QV-L"
     -> dpDipole[rho, ell] . dpMinus . GAD[mu] . dpPlus . GAD[rho], "QV-R" -> GAD[rho] . dpMinus
     . GAD[mu] . dpPlus . dpDipole[rho, -ell]|>;

dpTrace[word_] :=
    Factor[ExpandScalarProduct[Contract[DiracSimplify[DiracTrace[DotSimplify[FCI[word], Expanding
         -> True]], DiracTraceEvaluate -> True]]]];

dpLeft = GSD[rMinus] + M;
dpRight = GSD[rPlus] - M;

dpDual = I FVD[rMinus - rPlus, mu] GA[5];

dpGram = dpTrace[dpLeft . dpDipole[mu, dpPhoton] . dpRight . dpDual];

dpProjected = Map[Factor[dpTrace[dpLeft . # . dpRight . dpDual] / dpGram]&, dpWords];

dpDen = FAD[{ell, lambda}, {ell - rMinus, M}, {ell + rPlus, M}];

dpPV =
    Association @
        KeyValueMap[
            Function[{id, value},
                Print["Fresh placement reduction: ", id];
                id -> Factor[TID[value dpDen, ell, ToPaVe -> True] / (I Pi^2)]
            ],
            dpProjected
        ];

dpUVexpr = Map[# /. {A0[z_] :> z / Epsilon, B0[___] :> 1 / Epsilon, C0[___] -> 0}&, dpPV];

dpUV = Map[FullSimplify[Limit[Epsilon (# /. D -> 4 - 2 Epsilon), Epsilon -> 0]]&, dpUVexpr];

dpRational =
    Association @
        KeyValueMap[
            Function[{id, value},
                id -> FullSimplify[Limit[(value /. D -> 4 - 2 Epsilon) - dpUV[id] / Epsilon,
                     Epsilon -> 0]]
            ],
            dpUVexpr
        ];

dpFinite =
    Association @
            KeyValueMap[
                Function[{id, value},
                    id -> FullSimplify[(value /. D -> 4) + dpRational[id]]
                ],
                dpPV
            ] /. {A0[z_] :> Abar[z], B0[t_, a_, b_] :> Bbar[t, a, b]};

dpSum = FullSimplify[Total[Values[dpFinite]] + dpSelf["OnShellZ2"]];

dpComparisons =
    Association @
        KeyValueMap[
            Function[{id, value},
                id -> <|"ProjectedNumeratorMatchesRetained" -> FullSimplify[value - dpRaw["ProjectedNumerators"
                    ][id]] === 0, "SymbolicDPVMatchesRetained" -> FullSimplify[dpPV[id] - dpOld["PV"][id]] ===
                    0, "FinitePVMatchesRetained" -> FullSimplify[dpFinite[id] - dpOld["FiniteAnalyticPV"][id]]
                    === 0|>
            ],
            dpProjected
        ];

dpEntries = Select[dpInventory["Diagrams"], MemberQ[Keys[dpWords], #["ID"]]&];

dpChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "ThreeDistinctSingleDipoleWords" -> Length[
    DeleteDuplicates[Values[dpWords]]] === 3, "ThreeInventoryIDsEachWeightOne" -> Sort[Lookup[dpEntries,
     "ID"]] === Sort[Keys[dpWords]] && Lookup[dpEntries, "Weight"] === {1, 1, 1}, "SameOnShellDualNorm"
     -> dpGram === 2 s (4 M^2 - s) && dpGram === dpRaw["Gram"], "AllThreeFreshProjectedNumeratorsMatch"
     -> And @@ Lookup[Values[dpComparisons], "ProjectedNumeratorMatchesRetained"], "AllThreeFreshSymbolicDPVMatch"
     -> And @@ Lookup[Values[dpComparisons], "SymbolicDPVMatchesRetained"], "AllThreeFreshFinitePVMatch"
     -> And @@ Lookup[Values[dpComparisons], "FinitePVMatchesRetained"], "InternalVertexIncomingMomentumSign"
     -> DiracSimplify[dpDipole[rho, ell] + dpDipole[rho, -ell]] === 0, "FreshUVResiduesZeroMinusTwoMinusTwo"
     -> Values[dpUV] === {0, -2, -2}, "BothInternalPlacementsNonzeroAndEqualAfterIntegration" ->
     dpPV["QV-L"] =!= 0 && FullSimplify[dpPV["QV-L"] - dpPV["QV-R"]] === 0, "RenormalizedQEDSumContainsAllThreeOnce"
     -> FullSimplify[dpSum - dpRen["ExactQEDFinitePV"]] === 0|>;

dpInputNames = {"qed_projected_integrands.wl", "qed_vertex_results.wl", "qed_vertex_checks.json",
     "renormalized_result.wl", "qed_self_energy_results.wl", "diagram_inventory.json"};

dpResult = <|"Scope" -> "Fresh Dirac projection, D-dimensional TID/PV, UV and finite rational terms for all three QED dipole placements; comparison to retained full renormalized sum. No numerical or source-loop rerun.",
     "PlacementMomenta" -> <|"QV-0" -> "hard incoming q=rMinus+rPlus", "QV-L" -> "upper tau-minus endpoint, incoming +ell",
     "QV-R" -> "lower tau-plus endpoint, incoming -ell"|>, "FreshPV" -> dpPV, "FreshUVResidues"
     -> dpUV, "FreshFinitePV" -> dpFinite, "PerPlacementChecks" -> dpComparisons, "Checks" -> dpChecks,
     "AllPassed" -> And @@ Values[dpChecks], "WolframVersion" -> $Version, "FeynCalcVersion" ->
     $FeynCalcVersion|>;

(* Exports: computed records *)

Put[dpResult, FileNameJoin[{dpOut, "dipole_placement_audit.wl"}]];

Export[FileNameJoin[{dpOut, "dipole_placement_checks.json"}], <|"Scope" -> dpResult["Scope"
    ], "Checks" -> dpChecks, "AllPassed" -> dpResult["AllPassed"], "PerPlacementChecks" -> dpComparisons, "WolframVersion"
     -> $Version, "FeynCalcVersion" -> $FeynCalcVersion|>, "RawJSON"];

Print["Placement checks: ", dpChecks];
If[!And @@ Values[dpChecks],
    Exit[2]
];
