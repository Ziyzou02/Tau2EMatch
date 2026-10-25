(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Imports: no external files. *)
(* Exhaustive affine endpoint and signed overlap assignment for the leading
   static Ehat matrix. This certifies the endpoints used in the separate
   bivariate Gamma15 R operation; it does not perform the latter operation. *)

ClearAll["Global`*"];

eaRoot = Nest[DirectoryName, $InputFileName, 4];

eaOut = FileNameJoin[{eaRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

eaNames = {"trace_ehat_pblock_regions.wl", "trace_ehat_single_ir.wl", "trace_ehat_double_ir.wl",
     "trace_ehat_double_ir_scalar.wl", "trace_ehat_pblock_integrated.wl", "mixed_feedback_all_eps.wl"
    };

eaPaths = FileNameJoin[{eaOut, #}]& /@ eaNames;
eaInputs = AssociationThread[eaNames, Get /@
     eaPaths];

eaRegions = eaInputs["trace_ehat_pblock_regions.wl"];
eaSingle = eaInputs["trace_ehat_single_ir.wl"
    ];

eaDouble = eaInputs["trace_ehat_double_ir.wl"];
eaScalar = eaInputs["trace_ehat_double_ir_scalar.wl"
    ];

eaHard = eaInputs["trace_ehat_pblock_integrated.wl"];
eaE3 = eaInputs["mixed_feedback_all_eps.wl"
    ];

(* Momentum equations are covariant: coefficients multiply independent
   loop vectors k,ell and the fixed nonzero external K. Rank tests enumerate
   every nonempty, consistent denominator-zero affine subspace. *)

eaLines = <|"k" -> {1, 0, 0}, "K-k" -> {-1, 0, 1}, "ell" -> {0, 1, 0}, "ell+k" -> {1, 1, 0},
     "ell+K" -> {0, 1, 1}|>;

eaSets =
    Select[
        Subsets[Keys[eaLines], {1, 5}],
        Function[names,
            With[{matrix = Lookup[eaLines, names]},
                MatrixRank[matrix[[All, {1, 2}]]] === MatrixRank[matrix]
            ]
        ]
    ];

eaCanonical[names_List] :=
    DeleteCases[RowReduce[Lookup[eaLines, names]], {0, 0, 0}];

eaIntersections =
    Map[
        Function[group,
            With[{matrix = eaCanonical[First[group]]},
                <|"CodimensionInLoopVectors" -> MatrixRank[matrix], "CanonicalMomentumEquations"
                     -> matrix, "DenominatorSubsetsDefiningSameSubspace" -> group|>
            ]
        ],
        GatherBy[eaSets, eaCanonical]
    ];

eaSingles = Select[eaIntersections, #["CodimensionInLoopVectors"] === 1&];

eaPairs = Select[eaIntersections, #["CodimensionInLoopVectors"] === 2&];

eaLogIR = eaRegions["LogarithmicCombinedIREndpointIDs"];

eaSectors = {"Mass", "Momentum", "Combined"};

eaHardSeries = Append[eaHard["SectorSeries"], "Combined" -> eaHard["CombinedPhysicalOutgoingSeries"
    ]];

(* Each double-soft quotient scales as v^(-1-2eps), with v the squared
   soft-photon momentum after the tau bubble. The IR radial integral is
   -1/(2eps), whereas a UV radial integral is +1/(2eps). *)

eaIRPrediction = Association @ Table[sector -> FullSimplify[Limit[-Exp[EulerGamma eps] eaScalar[
    "CornerSumTauIntegrated"][sector] / (2 eps Gamma[2 - eps] I), eps -> 0]], {sector, eaSectors
    }];

eaActualHardFinite = Association @ Table[sector -> FullSimplify[SeriesCoefficient[eaHardSeries[
    sector] / I, 0]], {sector, eaSectors}];

eaSoftExact = FullSimplify[-eaE3["ExactOutgoingDipoleCoefficient"] / (3 (4 - 2 eps)) /. muScale
     -> M];

eaExpectedRatio = 2 / (3 (4 - 2 eps));

eaChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "AllSixActualInputStageChecksPassed"
     -> And @@ (And @@ Values[#["Checks"]]& /@ Values[eaInputs]), "EveryNonemptyDenominatorZeroIntersectionEnumerated"
     -> Length[eaSingles] === 5 && Length[eaPairs] === 4, "NineAffineIntersectionsMatchDegreeInventory"
     -> Length[eaIntersections] === Count[eaRegions["EndpointRecords"], r_ /;
     r["Kind"] === "IR"
    ], "AllFiniteKInnerUVSubspacesConvergent" -> eaRegions["AllFixedKUVEndpointsConvergent"], "OnlyFourLogarithmicMasslessIRCandidates"
     -> Sort[eaLogIR] === Sort[{"IR_k_soft", "IR_K_minus_k_soft", "IR_k_and_ell_soft", "IR_K_minus_k_and_ell_plus_K_soft"
    }], "BothSinglePhotonCographsZeroAtGenericD" -> eaSingle["AllResidualTauCographsZero"], "BothDoubleSoftCornersDerivedWithOriginalGamma5Position"
     -> eaDouble["IntegratedDoubleSoftEndpointCoverageComputed"], "DirectScalarOverlapQuotientMatchesTensorBoxAtAllD"
     -> And @@ (FullSimplify[# - eaExpectedRatio] === 0& /@ Values[eaScalar["RatioToIncomingE3Kernel"
    ]]), "BothTranslatedLogCornersEqualBeforeRadialIntegration" -> And @@ Table[FullSimplify[eaScalar[
    "Records"][[j]]["TauIntegratedExact"] - eaScalar["Records"][[j + 3]]["TauIntegratedExact"]]
     === 0, {j, 3}], "SignedIRRadialIntegralIndependentlyReproducesAllThreeHardBlockFiniteTerms"
     -> And @@ Table[eaIRPrediction[sector] === eaActualHardFinite[sector], {sector, eaSectors}
    ], "IncomingToOutgoingAndDipoleNormalizationMatchesIndependentTensorBridge" -> FullSimplify[
    (eaDouble["ExactDoubleSoftEMCoefficient"] /. {D -> 4 - 2 eps, muScale -> M}) - eaSoftExact]
     === 0, "HardPlusMassiveSoftPhysicalD4TraceCancelsAtFixedK" -> eaActualHardFinite["Combined"
    ] + (eaSoftExact /. eps -> 0) === 0, "TwoSurvivingDoubleSoftCornersDisjointAtFixedNonzeroK"
     -> MatrixRank[{{1, 0, 0}, {-1, 0, 1}}] > MatrixRank[{{1, 0}, {-1, 0}}]|>;

eaResult = <|"Scope" -> "Exhaustive fixed-K static-leading Ehat endpoint assignment and direct signed all-D E3 overlap bridge",
     "AllAffineIRIntersections" -> eaIntersections, "NonvanishingLogarithmicOverlapCorners" ->
    {"k=ell=0", "k=K,ell=-K"}, "SinglePhotonIntegratedCographs" -> 0, "SignedIRRadialIntegral"
    -> HoldForm[Integrate[v ^ (-1 - 2 eps), {v, 0, 1}] == -1 / (2 eps)], "AllDTwoCornerQuotientToIncomingE3"
     -> eaExpectedRatio, "IRPredictedMassMomentumCombinedHardBlockFinite" -> eaIRPrediction, "IndependentIBPHardBlockFinite"
     -> eaActualHardFinite, "MassiveSoftEndpointCoefficientExact" -> eaSoftExact, "OverlapAssignment"
     -> "The hard massless fixed-K block contains the two disjoint double-soft IR corners with the negative IR radial sign. The massive E3 soft region replaces these corners, with exact coefficient -G/(3D) in the normalized Ehat scalar. No extra photon-port or Bose factor is introduced. The scalar quotient 2/(3D), all-D tensor box, and the three independently integrated mass/p hard constants agree.",
     "NestedSinglePhotonFaces" -> "The complete single-photon tau cographs integrate to zero at generic D; their potentially nonuniform tau-soft faces are exactly the two explicitly retained double-soft corners. The other two compatible double corners and three tau-only single faces are convergent. No further fixed-K intersection exists.",
     "StaticLeadingEhatEndpointAssignmentComplete" -> And @@ Values[eaChecks], "Gamma15BivariateROperationComputedHere"
     -> False, "CompleteFourLoopMatching" -> False, "Checks" -> eaChecks|>;

eaResultPath = FileNameJoin[{eaOut, "trace_ehat_endpoint_assignment.wl"}];

(* Exports: computed records *)

Put[eaResult, eaResultPath
    ];

Export[FileNameJoin[{eaOut, "trace_ehat_endpoint_assignment_checks.json"}], <|"AllPassed" ->
     And @@ Values[eaChecks], "Checks" -> eaChecks,    "StaticLeadingEhatEndpointAssignmentComplete"
     -> And @@ Values[eaChecks], "CompleteFourLoopMatching" -> False|>, "RawJSON"];

Print["Ehat exact signed endpoint checks ", Count[Values[eaChecks], True], "/", Length[eaChecks
    ]];

If[!And @@ Values[eaChecks],
    Print[Select[eaChecks, Not[TrueQ[#]]&]];
    Exit[3]
];
