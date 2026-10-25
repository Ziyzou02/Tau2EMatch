(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Exact Gamma integration of the all-D massless Ehat angular p-block.
   Fixed K does not remove possible soft angular endpoints. All eps poles
   are retained before UV/IR separation and R* overlap subtraction. *)

ClearAll["Global`*"];

cgRoot = Nest[DirectoryName, $InputFileName, 4];

cgOut = FileNameJoin[{cgRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

cgIBPPath = FileNameJoin[{cgOut, "trace_ehat_pblock_ibp.wl"}];

cgMasterPath = FileNameJoin[{cgOut, "trace_33_pblock_masters.wl"}];

(* Imports: packages and retained inputs *)

cgIBP = Get[cgIBPPath];
cgMaster = Get[cgMasterPath];

(* Calculation *)

cgExactRules = {j[hv33Prop, 1, 1, 1, 1, 0] -> cgMaster["ExactMasters"]["BubbleProduct"], j[
    hv33Prop, 0, 1, 1, 0, 1] -> cgMaster["ExactMasters"]["MasslessChain"]};

cgSeriesRules = {j[hv33Prop, 1, 1, 1, 1, 0] -> (cgMaster["NormalizedMasterSeriesThroughThree"
    ]["BubbleProduct"] /. L -> 0), j[hv33Prop, 0, 1, 1, 0, 1] -> (cgMaster["NormalizedMasterSeriesThroughThree"
    ]["MasslessChain"] /. L -> 0)};

cgCalls = DeleteDuplicates[Cases[cgIBP["CombinedReduced"], _j, Infinity]];

cgRecords =
    Map[
        Function[call,
            <|"Master" -> call, "Coefficient" -> Factor[Coefficient[Expand[cgIBP["CombinedReduced"
                ]], call] /. d -> 4 - 2 eps], "ExactGamma" -> (call /. cgExactRules)|>
        ],
        cgCalls
    ];

cgExact = Exp[2 EulerGamma eps] Total[#["Coefficient"] #["ExactGamma"]& /@ cgRecords];

cgSeries = Association[KeyValueMap[#1 -> FullSimplify[Series[(#2 /. d -> 4 - 2 eps) /. cgSeriesRules,
     {eps, 0, 2}]]&, cgIBP["ReducedSectors"]]];

cgTotal = FullSimplify[cgSeries["Mass"] + 2 cgSeries["Momentum"]];

cgFactoredEvanSeries = FullSimplify[Series[cgTotal / (I (-2 eps)), {eps, 0, 1}]];

cgFinite = FullSimplify[SeriesCoefficient[cgTotal / I, 0]];

cgEpsilonOne = FullSimplify[SeriesCoefficient[cgTotal / I, 1]];

cgChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "ActualPBlockIBPChecksPassed"
     -> And @@ Values[cgIBP["Checks"]], "IndependentGammaMasterChecksPassed" -> And @@ Values[cgMaster[
    "Checks"]], "OnlyTwoDerivedGammaMastersRemain" -> Length[cgCalls] <= 2 && FreeQ[cgExact, _j
    ], "CombinedHardBlockRealAfterFactoringTraceI" -> FreeQ[FullSimplify[Normal[cgTotal] / I],
    Complex], "BothPhysicalLightJetsRetained" -> Sort[Keys[cgSeries]] === {"Mass", "Momentum"},
     "LaurentThroughEpsilonTwoRetained" -> Head[cgTotal] === SeriesData && cgTotal[[5]] >= 3|>;

cgData = <|"Scope" -> "Actual all-D raw massless bare Ehat angular p-block at fixed K; UV and IR poles not yet separated; complete four-loop R finite correction not inferred",
     "MSbarLoopNormalization" -> "Each p-block loop normalized by exp(gammaE eps); external K_E^2=1; both-loop Euclidean measures d^Dk/pi^(D/2)",
     "ReducedGammaRecords" -> cgRecords, "ExactGammaExpression" -> cgExact, "SectorSeries" -> cgSeries,
     "CombinedPhysicalOutgoingSeries" -> cgTotal, "SeriesAfterFactoringTraceIAndDMinus4" -> cgFactoredEvanSeries,
     "CombinedFiniteAfterFactoringTraceI" -> cgFinite, "CombinedEpsilonOneAfterFactoringTraceI"
     -> cgEpsilonOne, "TotalPhysicalRawBlockMassPower" -> "(K_E^2)^(-2-2eps)", "HardTriangleAllDTermsIncluded"
     -> True, "SourceH1WeightedRadialFactorIncluded" -> False, "MassiveTauSoftEndpointIncluded"
     -> False, "UVIRSeparationComputed" -> False, "CompleteRForestComputed" -> False, "CompleteFourLoopMatching"
     -> False, "Checks" -> cgChecks|>;

cgResultPath = FileNameJoin[{cgOut, "trace_ehat_pblock_integrated.wl"}];

(* Exports: computed records *)

Put[cgData, cgResultPath
    ];

Export[FileNameJoin[{cgOut, "trace_ehat_pblock_integration_checks.json"}], <|"AllPassed" ->
     And @@ Values[cgChecks], "Checks" -> cgChecks,    "CompleteFourLoopMatching" -> False|>, "RawJSON"];

Print["Ehat p-block integrated/I: ", cgTotal / I];

Print["Ehat p-block factoring I(D-4): ", cgFactoredEvanSeries];

If[!And @@ Values[cgChecks],
    Exit[3]
];
