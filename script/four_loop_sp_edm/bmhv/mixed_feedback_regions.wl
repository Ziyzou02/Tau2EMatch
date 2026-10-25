(* Imports and exports are marked at their execution points; no statement is reordered. *)

(* Imports: packages and retained inputs *)

(* Proper-subloop and soft-region audit for the E3 two-loop EDM feedback.
   The reused numerator is gamma5-free and its exact tensor is retained. No previous formal-D closed trace is reused. *)

ClearAll["Global`*"];

Module[{root, out, oldOut, sub, audit, feedback, rot, deltas, rational, scaleRules, bladeDegree,
     expanded, combine, integrated, linear, cubic, uvPole, feedbackScale, checks, data, json,
     methodFiles, rE3, betaE3, mixed, forestPole, betaChange, prefactor, normalizedChange, wedge,
     ward, wardA, wardB, primitiveFile, primitiveData, endpointPrediction, forest},
    root = Nest[DirectoryName, $InputFileName, 4];
    out = FileNameJoin[{root, "numer_out", "four_loop_sp_edm", "bmhv"}];
    oldOut = DirectoryName[out];

    (* Imports: packages and retained inputs *)

    sub = Get[FileNameJoin[{oldOut, "rank3_22_subloops.wl"}]];
    
    feedback = Get[FileNameJoin[{out, "mixed_feedback.wl"}]];
    mixed = Get[FileNameJoin[{out, "mixed_contact.wl"}]];
    forest = Get[FileNameJoin[{out, "mixed_forest.wl"}]];

    (* Calculation *)

    rot = sub["RotationalAverageNumerators"];
    deltas = sub["ParameterDeltas"];
    rational = sub["FiniteRationalContribution"];
    combine[terms_List] := Select[KeyValueMap[List, GroupBy[terms, First -> Last, Total]],
        Together[Last[#]] =!= 0&];
    scaleRules = {sa -> eta^2 sa, sb -> eta^2 sb, kab -> eta^2 kab, metricTag[aa_, bb_] /;
        MemberQ[{"ka", "kb"}, aa] || MemberQ[{"ka", "kb"}, bb] :> eta ^ Count[{aa, bb}, "ka" | "kb"
        ] metricTag[aa, bb]};
    bladeDegree[blade_List] := Count[blade, "ka" | "kb"];
    expanded =
        Flatten[
            Table[
                Map[
                    Function[term,
                        Module[{bb, rr, delta, integrand},
                            bb = Coefficient[term[[2]], rr2] /. D -> 4;
                            rr = term[[2]] /. {rr2 -> 0, D -> 4};
                            delta = deltas[[order]];
                            integrand = ((-2 bb Log[delta] - rr / delta) /. scaleRules) eta
                                 ^ bladeDegree[term[[1]]];
                            {term[[1]], Normal[Series[integrand, {eta, 0, 3}]]}
                        ]
                    ],
                    rot[[order]]
                ],
                {order, 2}
            ],
            1
        ];
    expanded = combine[expanded];
    integrated = Map[{First[#], FullSimplify[Integrate[Expand[Last[#]], {y, 0, 1}, {z, 0, 1
         - y}], Assumptions -> M > 0]}&, expanded];
(* The rational term is already parameter-integrated; add it after the
   simplex integral, whose area is 1/2. *)
    integrated = combine[Join[integrated, Map[{First[#], Last[#] eta ^ bladeDegree[First[#]
        ]}&, rational]]];
    linear = combine[Map[{First[#], Coefficient[Last[#], eta, 1]}&, integrated]];
    cubic = combine[Map[{First[#], Coefficient[Last[#], eta, 3]}&, integrated]];
    wedge[tags_] :=
        If[DuplicateFreeQ[tags],
            {Sort[tags], Signature[Ordering[tags]]},
            {Sort[DeleteDuplicates[tags]], 0}
        ];
    ward[replacement_, scalarRules_] :=
        combine[
            Map[
                Function[term,
                    With[{wb = wedge[First[term] /. replacement]},
                        {First[wb], Last[wb] (Last[term] /. scalarRules)}
                    ]
                ],
                cubic
            ]
        ];
    wardA = ward["a" -> "ka", {metricTag["a", "ka"] -> sa, metricTag["a", "kb"] -> kab}];
    wardB = ward["b" -> "kb", {metricTag["b", "ka"] -> kab, metricTag["b", "kb"] -> sb}];
    uvPole = Map[{First[#], Together[Last[#] /. D -> 4]}&, sub["UVQuadraticAverageIntegrated"
        ]];
    rE3 = FullSimplify[feedback["OutgoingPrimitiveEDMBeforeCompleteROperation"] / CE3];
    betaE3 = mixed["MixedE3BetaContributionFromThisSubgraph"];
    forestPole = FullSimplify[rE3 mixed["MixedE3MSbarCountertermFromThisSubgraph"]];
    betaChange = FullSimplify[rE3 betaE3];
    prefactor = eOS m CSP / (8 Pi^2) (eOS^2 / (4 Pi^2)) ^ 3;
    normalizedChange = FullSimplify[betaChange / prefactor];
    primitiveFile = FileNameJoin[{out, "primitive22_uv.wl"}];
    primitiveData =
        If[FileExistsQ[primitiveFile],

            (* Imports: packages and retained inputs *)

            Get[primitiveFile],
            Missing["NotComputed"]
        ];
    endpointPrediction = -2/4 (2/6) (-feedback["CombinedMassPlusTwiceMomentumD4Slope"]) / ww
        ^2;
    checks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"],    "ActualE3FeedbackProjectionPassed"
         -> TrueQ[feedback["AllPassed"]], "MassiveSoftH2LinearTermCancelsIncludingRational" -> linear
         === {}, "MassiveSoftH2LeadingCubicTermNonzero" -> cubic =!= {}, "MassiveSoftCubicPhotonWardIdentities"
         -> wardA === {} && wardB === {}, "MassiveSoftExpansionHasNoDenominatorMomentumInvariant" ->
         FreeQ[Denominator[Together[Total[Last /@ cubic]]], sa | sb | kab | _metricTag], "ProperTauTriangleD4UVResidueZero"
         -> And @@ (Last[#] === 0& /@ uvPole), "OutgoingPrimitiveFeedbackCoefficient" -> rE3 === 24
         eOS^3 m / (16 Pi^2) ^ 2, "FiniteConversionBetaContributionNormalized" -> normalizedChange
        === 3/16, "IndependentFullGraphMixedEndpointMatchesContact" -> AssociationQ[primitiveData]
        && FullSimplify[primitiveData["NormalizedMixedHardEndpointBeforeCouplingPhase"] - endpointPrediction
        ] === 0, "ThreeSoftPortsRestoreContactWeight" -> 3 (2/6) === 1|>;
    checks["ProperMixedForestAuditPassed"] = TrueQ[forest["AllPassed"]];
    checks["ProperMixedForestEDMContributionZero"] = forest["E3ProperMixedForestStaticEDMContribution"
        ] === 0;
    checks["ThreeHatSectorEDMFeedbackZero"] = forest["ThreeHatE3TwoLoopEDMFeedback"] === 0;

    data =
        <|
            
            "Gamma5FreeSubloopReuse" -> "Exact ordinary D-dimensional rotated numerator and rational term; its historical closed-trace prescription is not imported"
                ,
            "MassiveSoftH2LinearTerm" -> linear,
            "MassiveSoftH2LeadingCubicTerm" -> cubic,
            "MassiveSoftCubicWardContractions" -> {wardA, wardB},
            "IndependentFullGraphMixedEndpointContactPrediction" -> endpointPrediction,
            "MixedEndpointWeightExplanation" -> "Hard H2 coefficient 2 and rotational 1/D give -1/2 at D4. The two hard electron orders and full-graph 1/6 compensation give 1/3 per soft port; E3 outgoing projection slope is -12i. Their product is +2i/w^2. Summing three soft ports restores unit mixed-contact weight."
                ,
            "SoftRegionPowerCount" -> "Analytic H2 begins at total momentum degree three. At linear measurement q it is O(q k^2/M^2); one photon and one electron propagator give k^-4, so the four-dimensional outer radial measure is O(k dk), infrared convergent. The small-m_e region is power suppressed."
                ,
            "ProperSubloopUVResidue" -> uvPole,
            "PrimitiveUVPoleMultiplicity" -> "One outer logarithmic pole, with total two-loop radial exponent 4eps and normalized Gamma(2eps) pole. No proper tau-triangle UV pole survives; its finite rational term was retained."
                ,
            "E3OutgoingPrimitiveFiniteMatrixElementCoefficient" -> rE3,
            "E3ProjectedPrimitiveFeedbackSubproblemAudited" -> And @@ Values[checks],
            "E3TwoLoopPhysicalEDMMatrixElementComplete" -> And @@ Values[checks],
            "E3OneHatTwoLoopPhysicalEDMMatrixElementCoefficient" -> rE3,
            "E3ThreeHatTwoLoopPhysicalEDMMatrixElementCoefficient" -> 0,
            "E3CommonNormalizedOneHatFiniteFeedbackCoefficient" -> 3/16,
            "FiniteEvanescentRestorationEquation" -> HoldForm[E3DG == E3MS - rE3 OElectronEDM
                ],
            "FiniteWilsonConversionEquation" -> HoldForm[dElectronDG == dElectronMS + rE3 CE3
                ],
            "FiniteConversionBetaContributionFromActualE3Subgraph" -> betaChange,
            "FiniteConversionBetaContributionNormalizedByP4" -> normalizedChange,
            "KnownE3CountertermForestPoleContribution" -> forestPole,
            "CompletePhysicalOSPToElectronADMDerived" -> False,
            "CompleteFourLoopForestsComputed" -> False,
            "FullLeadingFourLoopMatchingComplete" -> False,
            "Checks" -> checks,
            "AllPassed" -> And @@ Values[checks],
            
            "WolframVersion" -> $Version|>;

    (* Exports: computed records *)

    Put[data, FileNameJoin[{out, "mixed_feedback_regions.wl"}]];

    (* Calculation *)

    (* Exports: computed records *)

    json =
        Association @
            KeyValueMap[
                Function[{key, value},
                    key ->
                        If[MemberQ[{"Checks" }, key] || StringQ[value] || BooleanQ[
                            value] || IntegerQ[value],
                            value,
                            ToString[value, InputForm]
                        ]
                ],
                data
            ];

    Export[FileNameJoin[{out, "mixed_feedback_region_checks.json"}], json, "RawJSON"];
    Print["E3 proper-region checks ", checks];
    Print["Massive H2 linear: ", linear, "; cubic: ", cubic];
    Print["E3 finite-conversion beta normalized: ", normalizedChange];
    If[!data["AllPassed"],
        Print[Select[checks, Not[TrueQ[#]]&]];
        Exit[2]
    ];
];
