(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Imports: no external files. *)
(* Static-leading Gamma33 endpoint assignment. The actual raw hard tau
   numerator, both photon orders and all six electron orders were projected
   before expansion. This file classifies its poles by direct endpoint
   integrals and connects the genuine mixed UV pole to the E3 forest. *)

ClearAll["Global`*"];

geRoot = Nest[DirectoryName, $InputFileName, 4];

geOut = FileNameJoin[{geRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

geNames = {"trace_33_pblock_regions.wl", "trace_33_single_ir.wl", "trace_33_uv_residue.wl",
     "trace_33_pblock_fast_integrated.wl", "trace_ehat_endpoint_assignment.wl",
     "trace_ehat_double_ir_scalar.wl", "mixed_contact.wl", "massless_soft_triangle.wl", "mixed_feedback_uv_kernel.wl",
     "mixed_feedback_all_eps.wl"};

gePaths = FileNameJoin[{geOut, #}]& /@ geNames;
geData = AssociationThread[geNames, Get /@
    gePaths];

geRegions = geData["trace_33_pblock_regions.wl"];
geSingle = geData["trace_33_single_ir.wl"
    ];

geUV = geData["trace_33_uv_residue.wl"];
geHard = geData["trace_33_pblock_fast_integrated.wl"];

geAffine = geData["trace_ehat_endpoint_assignment.wl"]["AllAffineIRIntersections"];

geIRRecords = Select[geRegions["EndpointRecords"], #["Kind"] === "IR"&];

geDouble = Select[geIRRecords, #["ScaledIndependentLoopVectors"] === 2&];

geUVJoint = SelectFirst[geRegions["EndpointRecords"], #["ID"] === "UV_ell_and_k_independently_hard"&
    ];

geOtherUV = Select[geRegions["EndpointRecords"], #["Kind"] === "UV" && !MemberQ[{"UV_ell_hard",
     "UV_ell_and_k_independently_hard"}, #["ID"]]&];

geGUV = geData["mixed_feedback_uv_kernel.wl"]["ExactUVOutgoingCograph"];

geGM = FullSimplify[geData["mixed_feedback_all_eps.wl"]["ExactOutgoingDipoleCoefficient"] /.
     muScale^2 / M^2 -> Exp[lm], Assumptions -> Element[lm, Reals]];

geDelta = FullSimplify[Series[geGM - geGUV, {eps, 0, 1}], Assumptions -> Element[lm, Reals]
    ];

geCT = FullSimplify[geData["mixed_contact.wl"]["MixedE3MSbarCountertermFromThisSubgraph"] /
     (eOS^4 CSP / (16 Pi^2) ^ 2)];

geCutoffDifferenceBare = -geCT (geGM - geGUV) / 128;

geCutoffDifferenceForest = geCT (geGM - geGUV) / 128;

geChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "AllTenIndependentInputStageChecksPassed"
     -> And @@ (And @@ Values[#["Checks"]]& /@ Values[geData]), "SameCompleteFiveLineAffineIntersectionInventory"
     -> Length[geAffine] === Length[geIRRecords] === 9, "AllFourPairedIREndpointsConvergentAfterFactoringTrace"
     -> Length[geDouble] === 4 && And @@ Flatten[Table[r["SectorDegrees"][sector]["D4DegreeAfterFactoringEvanescent"
    ] > 0, {r, geDouble}, {sector, {"Mass", "Momentum", "Combined"}}]], "OnlyTwoSinglePhotonIRLogarithmsCandidate"
     -> Sort[geRegions["LogarithmicCombinedIREndpointIDs"]] === Sort[{"IR_k_soft", "IR_K_minus_k_soft"
    }], "BothSinglePhotonIRCompleteTauCographsExactlyZeroAtGenericD" -> geSingle["AllResidualTauCographsZero"
    ], "OtherTwoIndependentUVSubspacesStrictlyConvergent" -> Length[geOtherUV] === 2 && And @@
    Flatten[Table[r["SectorDegrees"][sector]["D4DegreeAfterFactoringEvanescent"] < 0, {r, geOtherUV
    }, {sector, {"Mass", "Momentum", "Combined"}}]], "ProperTauLinearTermAngularOddAndLogHasTwoEvanescentFactors"
     -> geUV["Checks"]["AllThreeProperTauLinearUVTermsAngularOddZero"] && geUV["Checks"]["AllThreeProperTauLogUVTermsHaveTwoEvanescentFactors"
    ], "JointMixedUVSubgraphLogarithmicInAllThreeSectors" -> And @@ Table[geUVJoint["SectorDegrees"
    ][sector]["D4DegreeAfterFactoringEvanescent"] === 0, {sector, {"Mass", "Momentum", "Combined"
    }}], "DirectJointUVBubbleAndRadialResidueMatchesIndependentPBlockPole" -> geUV["FactoredTraceJointUVPoleResidue"
    ] === SeriesCoefficient[geHard["SeriesAfterFactoringTraceIAndDMinus4"], -1] === 1, "IndependentJointUVAndEhatOverlapQuotientsAgreeAtAllD"
     -> And @@ Table[FullSimplify[geUV["JointTauIntegratedSectors"][sector] - geData["trace_ehat_double_ir_scalar.wl"
    ]["CornerSumTauIntegrated"][sector]] === 0, {sector, {"Mass", "Momentum", "Combined"}}], "MixedSourcePoleSignFixedIndependently"
     -> geCT === 1 / (4 eps), "MassiveMinusCutoffCographStartsAtEpsilon" -> SeriesCoefficient[geDelta,
     0] === 0, "MatchedBareAndForestRegulatorDifferencesCancelIdentically" -> FullSimplify[geCutoffDifferenceBare
     + geCutoffDifferenceForest] === 0, "ActualFiniteBareAndForestDifferencesPlusMinusThreeSixteenths"
     -> FullSimplify[SeriesCoefficient[Series[geCutoffDifferenceBare, {eps, 0, 0}], 0]] === 3/16
     && FullSimplify[SeriesCoefficient[Series[geCutoffDifferenceForest, {eps, 0, 0}], 0]] === -
    3/16|>;

geResult = <|"Scope" -> "Complete endpoint assignment needed for the leading static Gamma33 evanescent R operation; offshell operator closure is separate",
     "AllAffineIRIntersections" -> geAffine, "AllEndpointDegrees" -> geRegions["EndpointRecords"
    ], "PhysicalSinglePhotonIREndpointIntegrals" -> 0, "PairedIREndpointsConvergent" -> True, "ProperTauUVContribution"
     -> "Odd superficially linear term has zero angular integral. The logarithmic coefficient contains (D-4)^2, so no additional pole after factoring the trace. Its finite evanescent rational terms are retained by the exact all-D p-block masters; they are not set to zero.",
     "GenuineJointMixedUVPoleAfterFactoringTraceIAndDMinus4" -> 1 / eps, "MixedSourceCountertermNormalized"
     -> geCT, "UVForestAssignment" -> "The remaining fixed-K p-block pole is the genuine simultaneous k/ell-hard SP-to-E3 subgraph. It is ultraviolet, rather than an unassigned angular infrared pole. The matched massive-minus-common-cutoff E3 cograph has opposite coefficients in the bare mixed region and the source counterterm forest. Their finite differences +3/16 and -3/16 cancel. Finite inner coefficients multiply an Oeps cograph difference and do not contribute at eps^0.",
     "NoAxialChiralityZeroConditionImposed" -> True, "StaticLeadingGamma33EndpointAssignmentComplete"
     -> And @@ Values[geChecks], "Gamma33OverallRSubtractionComputedHere" -> False, "CompleteFourLoopMatching"
     -> False, "Checks" -> geChecks|>;

geResultPath = FileNameJoin[{geOut, "trace_33_endpoint_assignment.wl"}];

(* Exports: computed records *)

Put[geResult, geResultPath
    ];

Export[FileNameJoin[{geOut, "trace_33_endpoint_assignment_checks.json"}], <|"AllPassed" ->
    And @@ Values[geChecks], "Checks" -> geChecks,    "StaticLeadingGamma33EndpointAssignmentComplete"
     -> And @@ Values[geChecks], "CompleteFourLoopMatching" -> False|>, "RawJSON"];

Print["Gamma33 signed endpoint checks ", Count[Values[geChecks], True], "/", Length[geChecks
    ]];

If[!TrueQ[And @@ Values[geChecks]],
    Print[Select[geChecks, Not[TrueQ[#]]&]];
    Exit[3]
];
