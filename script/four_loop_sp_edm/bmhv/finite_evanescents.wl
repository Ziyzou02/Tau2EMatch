(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* BMHV finite evanescent sectors: H2 grade4 times grade4, and H1 grade2
   times H3 grade6 after the complete H1 subloop R subtraction.
   The leading static q jet is extracted before the soft limits. All
   internal photon momenta are D-dimensional; only external p,q are barred. *)

ClearAll["Global`*"];

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

FCSetDiracGammaScheme["BMHV"];

(* Calculation *)

feRoot = DirectoryName[DirectoryName[DirectoryName[DirectoryName[$InputFileName]]]];

feOut = FileNameJoin[{feRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

feTracePath = FileNameJoin[{feOut, "trace_algebra.wl"}];

feExtraPath = FileNameJoin[{feOut, "trace_extra_grades.wl"}];

feRotationPath = FileNameJoin[{feOut, "projector_rotations.wl"}];

(* Imports: packages and retained inputs *)

feTrace = Get[feTracePath];
feExtra = Get[feExtraPath];
feRotations = Get[feRotationPath];

(* Calculation *)

feCombine[terms_List] :=
    Select[KeyValueMap[List, GroupBy[terms, First -> Last, Total]], Together[#[[2]]] =!= 0&
        ];

feWedgeLinear[linear_List] :=
    feCombine[
        Flatten[
            Map[
                Function[terms,
                    With[{tags = First /@ terms},
                        If[DuplicateFreeQ[tags],
                            {{Sort[tags], Signature[Ordering[tags]] Times @@ (Last /@ terms
                                )}},
                            {}
                        ]
                    ]
                ],
                Tuples[linear]
            ],
            1
        ]
    ];

feV0 = {{"l", 1}};
feV1 = Join[feV0, {{"ka", 1}}];
feV2 = Join[feV1, {{"kb", 1}}];

feGamma4 = feCombine[Join[feWedgeLinear[{{{"b", 1}}, feV1, {{"a", 1}}, feV0}], feWedgeLinear[
    {feV2, {{"b", 1}}, {{"a", 1}}, feV0}], feWedgeLinear[{feV2, {{"b", 1}}, feV1, {{"a", 1}}}]]
    ];

feWard4 = Table[!DuplicateFreeQ[First[First[feGamma4]] /. rule], {rule, {"a" -> "ka", "b" ->
     "kb"}}];

feGamma4Reversed = ({Sort[#[[1]]], Signature[Ordering[#[[1]]]] #[[2]]}& /@ (feGamma4 /. {"a"
     -> "b", "b" -> "a", "ka" -> "kb", "kb" -> "ka"}));

(* In literal4D every grade4 blade is proportional to gamma5, so their
   symmetric product has no gamma5 trace. The independent BMHV six-D
   witness is nonzero; the integral convergence is essential. *)

feGamma4Matrices = {DiagonalMatrix[{1, 1, -1, -1}], Sequence @@ Table[ArrayFlatten[{{ConstantArray[
    0, {2, 2}], PauliMatrix[j]}, {-PauliMatrix[j], ConstantArray[0, {2, 2}]}}], {j, 3}]};

feP4 = I (I Dot @@ feGamma4Matrices);

feFourBlade = Dot @@ feGamma4Matrices;

feAllBar44 = Tr[feP4 . (feFourBlade . feFourBlade + feFourBlade . feFourBlade)];

feTrianglesUV = 3 - (4 - 2 eps) / 2;

feBoxUV = 4 - (4 - 2 eps) / 2;

(* Entries are total scaling degrees, including the full differential
   measure, not the radial measure. A soft degree>0 and a hard degree<0
   establish convergence. Logs do not change these strict inequalities.
   One-hard tau soft corners and fixed linear-combination ports are included. *)

feRegions44 = {<|"Region" -> "AllOuterSoft", "Limit" -> "IR", "Measure" -> 8, "Photons" ->
    -6, "ElectronJet" -> -3, "TauSoftRank4" -> 1, "TauOtherRank4" -> 2|>, <|"Region" -> "OneOtherPhotonSoft",
     "Limit" -> "IR", "Measure" -> 4, "Photons" -> -2, "ElectronJet" -> -2, "TauSoftRank4" -> 0,
     "TauOtherRank4" -> 1|>, <|"Region" -> "SourcePortSumSoft", "Limit" -> "IR", "Measure" -> 4,
     "Photons" -> -2, "ElectronJet" -> -2, "TauSoftRank4" -> 1, "TauOtherRank4" -> 1|>, <|"Region"
     -> "OneIndependentHard", "Limit" -> "UV", "Measure" -> 4, "Photons" -> -4, "ElectronJet" ->
     -1, "TauSoftRank4" -> -1, "TauOtherRank4" -> -1|>, <|"Region" -> "BackToBackHardFixedSourcePort",
     "Limit" -> "UV", "Measure" -> 4, "Photons" -> -4, "ElectronJet" -> -1, "TauSoftRank4" -> 0,
     "TauOtherRank4" -> -1|>, <|"Region" -> "AllOuterHard", "Limit" -> "UV", "Measure" -> 8, "Photons"
     -> -6, "ElectronJet" -> -3, "TauSoftRank4" -> -1, "TauOtherRank4" -> 0|>};

feRegions26 = {<|"Region" -> "AllOuterSoft", "Limit" -> "IR", "Measure" -> 8, "Photons" ->
    -6, "ElectronJet" -> -3, "H1HatDipole" -> 1, "H3RankSix" -> 2|>, <|"Region" -> "SourcePortSumSoft",
     "Limit" -> "IR", "Measure" -> 4, "Photons" -> -2, "ElectronJet" -> -2, "H1HatDipole" -> 1,
     "H3RankSix" -> 1|>, <|"Region" -> "OneOtherPhotonSoft", "Limit" -> "IR", "Measure" -> 4, "Photons"
     -> -2, "ElectronJet" -> -2, "H1HatDipole" -> 0, "H3RankSix" -> 1|>, <|"Region" -> "OneIndependentHardTauSoftCorner",
     "Limit" -> "UV", "Measure" -> 4, "Photons" -> -4, "ElectronJet" -> -1, "H1HatDipole" -> 1,
     "H3RankSix" -> -1|>, <|"Region" -> "BackToBackHardFixedSourcePort", "Limit" -> "UV", "Measure"
     -> 4, "Photons" -> -4, "ElectronJet" -> -1, "H1HatDipole" -> 0, "H3RankSix" -> -1|>, <|"Region"
     -> "AllOuterHard", "Limit" -> "UV", "Measure" -> 8, "Photons" -> -6, "ElectronJet" -> -3,
    "H1HatDipole" -> 1, "H3RankSix" -> -2|>};

feRegionDegree[record_, factorKeys_List] :=
    Append[record, "Degree" -> Total[Lookup[record, factorKeys]]];

feRegions44 = feRegionDegree[#, {"Measure", "Photons", "ElectronJet", "TauSoftRank4", "TauOtherRank4"
    }]& /@ feRegions44;

feRegions26 = feRegionDegree[#, {"Measure", "Photons", "ElectronJet", "H1HatDipole", "H3RankSix"
    }]& /@ feRegions26;

feConvergence[records_] :=
    And @@
        (
            If[#["Limit"] === "IR",
                    #["Degree"] > 0,
                    #["Degree"] < 0
                ]& /@ records
        );

feMomentLookup = Association[ToString[#["BarredGramPowersXX_XY_YY"], InputForm] -> #["Average"
    ]& /@ feRotations["TwoMomentumGramMomentsThroughDegreeThree"]];

feAverage[expr_] :=
    Together[Total[Last[#] feMomentLookup[ToString[First[#], InputForm]]& /@ CoefficientRules[
        Expand[expr], {xb, zb, yb}]]];

feHatExamples = {x - xb, (x - xb) (y - yb), (z - zb) ^ 2, (x - xb) zb, (z - zb) xb};

feAveragedHatExamples = feAverage /@ feHatExamples;

feHatSlopeFinite = And @@ (FreeQ[Limit[# / (D - 4), D -> 4], Indeterminate | ComplexInfinity
     | DirectedInfinity]& /@ feAveragedHatExamples);

(* The UV pole must cancel before the evanescent limit. The exact symbolic
   identity works for an arbitrary finite bubble remainder and finite
   renormalized hat-dipole coefficient. *)

feBare26 = (D - 4) z26 (1 / eps + bFinite + eps bHigher);

feCounterterm26 = -(D - 4) z26 / eps;

feRSubtracted26 = Together[feBare26 + feCounterterm26];

feBareFinite26 = Limit[feBare26 /. D -> 4 - 2 eps, eps -> 0];

feCountertermFinite26 = Limit[feCounterterm26 /. D -> 4 - 2 eps, eps -> 0];

feRenormalizedFinite26 = Limit[feRSubtracted26 /. D -> 4 - 2 eps, eps -> 0];

feChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "BMHVSelected" -> FCGetDiracGammaScheme[
    ] === "BMHV", "Rank4ActualLoopIndependentNumerator" -> feGamma4 === {{{"a", "b", "ka", "kb"
    }, -1}}, "Rank4ReversePhotonOrderSameBlade" -> feGamma4Reversed === feGamma4, "Rank4BothPhotonWardContractions"
     -> And @@ feWard4, "Literal4DRank4SymmetricTraceZero" -> feAllBar44 === 0, "BMHVRank4HatTraceNotDropped"
     -> feTrace["IndependentSixDimensionalTraceChecks"][[3]] === -8, "Rank4ScalarTriangleSubloopsUVFinite"
     -> (feTrianglesUV /. eps -> 0) === 1, "Rank6ScalarBoxSubloopsUVFinite" -> (feBoxUV /. eps
    -> 0) === 2, "Rank6ActualLoopIndependentNumeratorAvailable" -> feExtra["Checks"]["ActualThreePhotonGrade6LoopIndependentNumerator"
    ], "AllSixRank4OuterRegionsConverge" -> Length[feRegions44] === 6 && feConvergence[feRegions44
    ], "AllSixRSubtractedRank2Rank6OuterRegionsConverge" -> Length[feRegions26] === 6 && feConvergence[
    feRegions26], "GlobalHatMomentExamplesVanishAtD4" -> And @@ (Together[# /. D -> 4] === 0& /@
     feAveragedHatExamples), "GlobalHatMomentSlopesAreFinite" -> feHatSlopeFinite, "BareHatBubblePoleGivesNonzeroFiniteTerm"
     -> feBareFinite26 === -2 z26, "HatBubbleCountertermCancelsThisFiniteTerm" -> feCountertermFinite26
     === 2 z26, "RSubtractedHatDipoleRank6FiniteLimitZero" -> feRenormalizedFinite26 === 0|>;

feResult = <|"Scope" -> "Exact BMHV rank4/rank4 and R-subtracted rank2/rank6 leading-power vanishing; rank3/rank3 and rank1/rank5 remain separate divergent sectors",
     "Rank4OrderedNumeratorPerMass" -> feGamma4, "BMHVGenericSymmetric44" -> feTrace["GenericSymmetric44"
    ], "BMHVGenericSymmetric26" -> feExtra["GenericSymmetric26"], "Rank4RegionBounds" -> feRegions44,
     "Rank2Rank6RSubtractedRegionBounds" -> feRegions26, "HatOrientationExamples" -> feAveragedHatExamples,
     "Rank2Rank6BareAndCountertermFinitePieces" -> {feBareFinite26, feCountertermFinite26}, "LeadingRank4Rank4PhysicalCoefficient"
     -> 0, "LeadingRSubtractedRank2Rank6PhysicalCoefficient" -> 0, "SubtractionCondition" -> "Subtract the physical and hat-hat H1 dipole bubble poles together before D4; renormalized evanescent Wilson coefficients are finite. No bare evanescent bubble pole is discarded.",
     "PowerBoundDerivation" -> "Massive tau denominators have no soft singularity. Each grade4/grade6 exterior blade is transverse and supplies the listed soft momenta. Single-hard tau soft corners bound the scalar triangle by K^-2 log(K/M) and the scalar box by (M^2 K^2)^-1; the simultaneous-hard limits give triangle K^-2 and box K^-4 up to logs. Electron static mass/p jets have maximum single-soft degree -2, joint-soft -3 and single-hard -1. The table includes linear-combination source-port limits.",
     "CompleteFourLoopMatching" -> False, "Checks" -> feChecks|>;

(* Exports: computed records *)

Put[feResult, FileNameJoin[{feOut, "trace_finite_evan_results.wl"}]];

Export[FileNameJoin[{feOut, "trace_finite_evan_checks.json"}], <|"AllPassed" -> And @@ Values[
    feChecks], "Checks" -> feChecks,    "WolframVersion" -> $Version, "FeynCalcVersion" -> $FeynCalcVersion, "CompleteFourLoopMatching"
     -> False|>, "RawJSON"];

Print["BMHV finite evanescent sectors: ", feChecks];

If[!And @@ Values[feChecks],
    Exit[2]
];
