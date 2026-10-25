(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Imports: packages and retained inputs *)

(* Aggregate actual scalar reductions, derive CT/RG, and audit fixed-IR mu cancellation.
   No literature anomalous dimension or finite matching number enters this calculation. *)

ClearAll["Global`*"];

(* Calculation *)

Global`$FeynCalcStartupMessages = False;

(* Imports: packages and retained inputs *)

Needs["FeynCalc`"];

Module[{root, out, source, vertex, self, soft, checks, sourcePole, qedPV, qedUVExpression,
    qedUV, qedFinite, muRepresentation, qedMuDerivative, deltaUV, counterterm, betaD, finiteCurrent,
     sourceFinite, muDerivative, softVertex, softCurrent, softExpected, betaLog, irCoefficient,
     staticQED, vertexCheck, selfCheck, runtime, inventory, inputFiles, jsonData,
     data, bL, bS, cS, phi, boolPass, finiteCheck, softZ2Expected,
     qedSummary, rgOnly, sourceRequired, vertexRequired, selfRequired, softRequired, numericalChecks},
    root = DirectoryName[DirectoryName[DirectoryName[$InputFileName]]];
    out = FileNameJoin[{root, "numer_out", "one_loop_tau_edm"}];
    rgOnly = Environment["ONE_LOOP_RG_ONLY"] === "1";

    (* Imports: packages and retained inputs *)

    source = Get[FileNameJoin[{out, "source_results.wl"}]];
    vertex = Get[FileNameJoin[{out, "qed_vertex_results.wl"}]];
    self = Get[FileNameJoin[{out, "qed_self_energy_results.wl"}]];
    soft = Get[FileNameJoin[{out, "soft_triangle.wl"}]];
    vertexCheck = Import[FileNameJoin[{out, "qed_vertex_checks.json"}], "RawJSON"];
    selfCheck = Import[FileNameJoin[{out, "qed_self_energy_checks.json"}], "RawJSON"];
    runtime = Import[FileNameJoin[{out, "runtime.json"}], "RawJSON"];
    inventory = Import[FileNameJoin[{out, "diagram_inventory.json"}], "RawJSON"];
    qedSummary = Get[FileNameJoin[{out, "qed_results.wl"}]];

    (* Calculation *)


    (* Required physical fields must be present and literally True;
       metadata and malformed check values are never filtered into success. *)
    boolPass[a_Association, required_List] := required =!= {} && AllTrue[Lookup[a, required, False], TrueQ];
    sourceRequired = {"NumeratorIdentitySymbolicD", "WickSigns", "IncomingPhotonPhase", "BubblePV", "VectorBubbleShift", "HartreeScalarPhotonIntegratesToZero", "HartreePseudoscalarPhotonTraceZero", "HartreePseudoscalarPhotonIntegralZero", "PureDipoleAfterIntegration", "WardIdentity", "OnShellDdimensionalEDMProjector", "RawMeasureVsPVConversion", "Independent4DMatrixSign", "B0UVPole", "B0NoIRPole", "FeynmanParameterPrimitive", "FeynmanParameterEndpoint", "PhiStaticAnalyticLimit", "PhiThresholdAnalyticLimit", "StaticContinuation", "AnalyticThresholdBoundary", "SourceMuCancellation", "DipoleCountertermPoleCancellation", "BareCoefficientRGFromCounterterm", "TadpoleAllContractions", "CPMassAndExternalLegSubtraction"};
    vertexRequired = {"SymbolicDKeptThroughReduction", "ProjectorGramCorrect", "ExternalDipoleLongitudinal", "WardSumZero", "EDMAnapoleGramZero", "AnapoleSumZero", "ParameterUVMatchesPV", "ScalarC0RoutingCorrect", "LongitudinalTauDenominatorsCancel", "LongitudinalInternalDipolesZero"};
    selfRequired = {"CPselfOffShellForm", "CPselfVectorSumZero", "LSZNumeratorIdentity", "RealMassSubtractedAtPoleZero", "RealMassSubtractedPoleResidueZero", "InternalEDMTransverse", "SoftZ2FromExactVerified", "LongitudinalZ2IntegrandMinusOne"};
    softRequired = {"ExactInnerPrimitive", "SoftCorrectionVanishes", "HyperbolicPrimitive", "LowerEndpoint", "SpacelikeClosedExpression", "StaticInnerIntegral", "NoUVScale", "OnShellBubbleDerivativePrimitive", "OnShellBubbleDerivativeSoftLimit", "OnShellBubbleFiniteSoftConstant"};
    deltaUV = 1 / Epsilon - EulerGamma + Log[4 Pi];
    sourcePole = FullSimplify[Limit[Epsilon source["DipoleLoop"], Epsilon -> 0]];
    qedPV = Total[Values[vertex["PV"]]] + self["OnShellZ2PV"];
    qedUVExpression = qedPV /. {A0[x_] :> x / Epsilon, B0[___] :> 1 / Epsilon, C0[___] -> 0,
         B0Prime[___] -> 0};
    qedUV = FullSimplify[Limit[Epsilon (qedUVExpression /. D -> 4 - 2 Epsilon), Epsilon ->
        0]];
    qedFinite = FullSimplify[Total[Values[vertex["FiniteAnalyticPV"]]] + self["OnShellZ2"]]
        ;
    muRepresentation = qedFinite /. {Abar[x_] :> x (1 + Log[mu^2 / x]), Bbar[t_, x_, y_] :>
         Log[mu^2 / M^2] + finiteBubble[t, x, y]};
    qedMuDerivative = FullSimplify[mu D[muRepresentation, mu], Assumptions -> mu > 0 && M >
         0];
    counterterm = -(eOS^2 dR qedUV / (16 Pi^2) + sourcePole) deltaUV;
(* Bare e,d have canonical -eps running; C_SP has -2eps running.
   Obtain the 4D beta from the pole, retaining the operator's bare mu^eps. *)
    betaD = FullSimplify[-Limit[Epsilon counterterm - Epsilon eOS D[counterterm, eOS] - Epsilon
         dR D[counterterm, dR] - 2 Epsilon CSP D[counterterm, CSP], Epsilon -> 0]];
    sourceFinite = (source["DipoleRenormalizedSourcePart"] - dR) /. muScale -> mu;
    finiteCurrent = dR + eOS^2 dR qedFinite / (16 Pi^2) + sourceFinite;
    muDerivative = FullSimplify[betaD + eOS^2 dR qedMuDerivative / (16 Pi^2) + mu D[sourceFinite,
         mu], Assumptions -> mu > 0 && M > 0];
    softVertex = FullSimplify[Limit[Total[Values[vertex["FiniteAnalyticPV"]]] /. {Bbar[M^2,
         lambda^2, M^2] -> bL, Bbar[s, M^2, M^2] -> bS, C0[___] -> cS}, lambda -> 0] /. {bL -> Log[
        mu^2 / M^2] + 2, bS -> Log[mu^2 / M^2] + phi, cS -> soft["LeadingSoftClosed"]}];
    softZ2Expected = FullSimplify[-Log[mu^2 / M^2] + 4 M^2 soft["OnShellB0PrimeSoft"]];
    softCurrent = FullSimplify[softVertex + softZ2Expected];
    softExpected = -5 Log[mu^2 / M^2] - 4 - 2 Log[lambda^2 / M^2] + (-8 s + 8 (s - 2 M^2) phi
        ) / (4 M^2 - s) + (4 M^2 - 2 s) soft["LeadingSoftClosed"];
    betaLog = Log[(1 + beta) / (beta - 1)];
    irCoefficient = FullSimplify[-2 - (4 M^2 - 2 s) betaLog / (s beta) /. M^2 -> s (1 - beta
        ^2) / 4];
    (* Insert the independently integrated static C0 before setting s=0. *)
    staticQED = FullSimplify[-5 Log[mu^2 / M^2] - 4 - 2 Log[lambda^2 / M^2] + 4 M^2 soft["StaticLimit"
        ], Assumptions -> mu > 0 && M > 0 && lambda > 0];

    (* Imports: packages and retained inputs *)

    finiteCheck = If[rgOnly, <||>, Import[FileNameJoin[{out, "finite_crosscheck.json"}], "RawJSON"]];

    (* Calculation *)

    checks = <|"DiagramInventory" -> TrueQ[inventory["AllPassed"]], "CleanRuntime" -> TrueQ[
        runtime["AllPassed"]], "AllSourceChecks" -> boolPass[source["Checks"], sourceRequired], "AllQEDVertexChecks"
         -> boolPass[vertexCheck, vertexRequired], "AllQEDSelfEnergyChecks" -> boolPass[selfCheck, selfRequired], "LongitudinalGaugeCancellation"
         -> TrueQ[qedSummary["LongitudinalSum"] === 0], "TriangleIDsComplete" -> Sort[Keys[vertex["PV"
        ]]] === Sort[{"QV-0", "QV-L", "QV-R"}], "AllSoftPrimitiveChecks" -> TrueQ[soft["AllPassed"]] && boolPass[soft["Checks"], softRequired], "QEDUVReductionMatchesRecordedResidues" -> TrueQ[qedUV === Total[Values[vertex["UV"]]] +
         self["Z2UVPoleCoefficient"]], "QEDMuDerivativeFromActualPV" -> TrueQ[FullSimplify[qedMuDerivative
         - 2 qedUV] === 0], "SourceCountertermMatchesDerivedPole" -> TrueQ[FullSimplify[source["DipoleMSbarCounterterm"
        ] + sourcePole deltaUV] === 0], "CompleteDipolePoleCancellation" -> TrueQ[FullSimplify[eOS^
        2 dR qedUV / (16 Pi^2) + sourcePole + counterterm / deltaUV] === 0], "CompleteMuCancellationAtFixedLambda"
         -> TrueQ[muDerivative === 0], "SoftQEDReconstructedFromPV" -> TrueQ[FullSimplify[softCurrent
         - softExpected, Assumptions -> mu > 0 && M > 0 && lambda > 0] === 0], "SoftZ2ReconstructedFromPrimitive"
         -> TrueQ[FullSimplify[softZ2Expected - self["SoftZ2Finite"], Assumptions -> mu > 0 && M >
        0 && lambda > 0] === 0], "StaticIRLogCancels" -> FreeQ[staticQED, lambda], "StaticResultFinite"
         -> FreeQ[staticQED, Epsilon], "SoftIRCoefficientStaticLimitZero" -> TrueQ[Limit[irCoefficient,
         beta -> Infinity] === 0], "CPoddExternalLegResidueZero" -> TrueQ[self["RealMassSubtractedPoleResidue"
        ] === 0]|>;
    numericalChecks = If[rgOnly, <||>, <|
        "IndependentFiniteParameterCrosscheck" -> TrueQ[finiteCheck["AllPassed"]]|>];
    checks = Join[checks, numericalChecks, <|
        "QEDSummaryMatchesActualPV" -> TrueQ[qedSummary["TriangleProjectedPV"] === vertex["PV"]] && TrueQ[qedSummary["OnShellZ2"] === self["OnShellZ2"]]|>];
    inputFiles = {"source_results.wl", "source_checks.json", "qed_vertex_results.wl", "qed_vertex_checks.json",
         "qed_self_energy_results.wl", "qed_self_energy_checks.json", "soft_triangle.wl", "soft_triangle_checks.json",
         "diagram_inventory.json", "runtime.json", "qed_results.wl", "finite_crosscheck.json", "qed_finite_check_input.json",
         "qed_analytic_scalar_point.json"};
    If[rgOnly, inputFiles = Complement[inputFiles, {"finite_crosscheck.json", "qed_finite_check_input.json", "qed_analytic_scalar_point.json"}]];

    data = <|"AuditScope" -> If[rgOnly, "Symbolic one-loop local-dipole/source RG and pole/mu/analytic-soft checks only; independent finite numerical quadrature acceptance excluded", "Complete one-loop current audit including independent finite numerical checks"],
         "IncludesNumericalAcceptance" -> !rgOnly,
         "HomogeneousCSPADMStatus" -> "Not independently derived here; the article's homogeneous C_SP running is an external literature input (Jenkins et al., Eq. C.55)", "Scheme" -> "OS charge/current and real pole mass; MSbar dR=eOS*dMS/eMS and C_SP; NDR open lines; fixed lambda soft IR mass",
         "ExactQEDFinitePV" -> qedFinite, "SourceFinite" -> sourceFinite, "ExactRenormalizedCurrent"
         -> finiteCurrent, "Counterterm" -> counterterm, "QEDLoopUVResidue" -> qedUV, "QEDLoopMuDerivative"
         -> qedMuDerivative, "BetaDipoleDerivedFromBareCounterterm" -> betaD, "TotalMuDerivativeAtOneLoop"
         -> muDerivative, "LeadingSoftQEDCoefficient" -> softCurrent, "SoftIRLogCoefficient" -> irCoefficient,
         "StaticQEDCoefficient" -> staticQED, "SoftExpansionDomain" -> "lambda/M -> 0 at fixed s, away from threshold; exact lambda PV expression remains available",
         "MuAuditOrder" -> "include beta_dR on the tree term; beta inserted in one-loop terms is beyond one-loop; eOS,M are fixed",
         "IRScope" -> "UV mu cancellation is exact at this order at fixed lambda; finite-s virtual soft logarithm remains, independent of mu",
         "OffShellScope" -> "CP two-point function and real-mass/EOM remainder retained; no claim of full general off-shell EFT operator basis closure",
         "LiteratureCoefficientUsedAsInput" -> False, "Checks" -> checks, "AllPassed" -> AllTrue[Values[checks], TrueQ]|>;

    (* Exports: computed records *)

    Put[data, FileNameJoin[{out, If[rgOnly, "renormalization_rg_result.wl", "renormalized_result.wl"]}]];

    (* Calculation *)

    jsonData =
        Map[
            If[AssociationQ[#] || StringQ[#] || BooleanQ[#],
                #,
                ToString[#, InputForm]
            ]&,
            data
        ];

    (* Exports: computed records *)

    Export[FileNameJoin[{out, If[rgOnly, "renormalization_rg_checks.json", "renormalization_checks.json"]}], jsonData, "RawJSON"];
    Print["One-loop dipole beta: ", betaD];
    Print["Fixed-lambda mu derivative: ", muDerivative];
    Print["Renormalization audit: ", checks];
    If[!AllTrue[Values[checks], TrueQ],
        Exit[2]
    ];
];
