
(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Exact RG algebra for the leading source-plus-dipole matching.
   This is not a calculation of an unknown BMHV anomalous dimension.
   Unknown finite matching constants and candidate physical contact mixing
   remain explicit. The two-observable determinant tests the stronger claim
   that the electron observable is a function of the static tau dipole alone. *)

ClearAll["Global`*"];

Module[{root, out, oldOut, oneOut, threeOut, source, one, three, beta, kExpression, transfer,
     leadingGamma, tauRow, electronRow, observableMatrix, betaVector, derivative, determinant,
    finiteMap, transformedMatrix, invariantRemainder, counterexample, candidateGamma, candidateEvolution,
     candidateElectronRow, candidateTauRow, candidateResidual, candidateDifference, genericGamma,
     genericRow, genericWilson, genericProductDerivative, checks, data, files, json, conversionFile,
     conversionData, conversionAvailable, conversionAudit, conversionChecks, plan, main, svg, homogeneousBeta,
     loopAlpha, leadingWithFullBetaDerivative, requiredDipoleLog, correctedDipoleDerivative, rgSymbolicScope, onePath},
    root = Nest[DirectoryName, $InputFileName, 4];
    out = FileNameJoin[{root, "numer_out", "four_loop_sp_edm", "bmhv"}];
    oldOut = DirectoryName[out];
    oneOut = FileNameJoin[{root, "numer_out", "one_loop_tau_edm"}];
    threeOut = FileNameJoin[{root, "numer_out", "three_loop_tau_edm"}];
    If[!DirectoryQ[out],
        CreateDirectory[out, CreateIntermediateDirectories -> True]
    ];

    (* Imports: packages and retained inputs *)

    source = Get[FileNameJoin[{oneOut, "source_results.wl"}]];
    rgSymbolicScope = Environment["BMHV_RG_INPUT_SCOPE"] === "symbolic";
    onePath = FileNameJoin[{oneOut, If[rgSymbolicScope, "renormalization_rg_result.wl", "renormalized_result.wl"]}];
    one = Get[onePath];
    three = Get[FileNameJoin[{threeOut, "analytic_result.wl"}]];

    (* Calculation *)

    beta = source["SourceBetaFromCounterterm"];
    loopAlpha = alpha / (4 Pi);
    homogeneousBeta = FullSimplify[(one["BetaDipoleDerivedFromBareCounterterm"] - beta) / dR
        ];
    homogeneousBeta = homogeneousBeta /. eOS^2 -> 4 Pi alpha;
    leadingWithFullBetaDerivative = Expand[A3 (homogeneousBeta dR + 2 K) - 2 A3 K];
    requiredDipoleLog = -5 loopAlpha A3 dR (2 t);
    correctedDipoleDerivative = Expand[leadingWithFullBetaDerivative + D[requiredDipoleLog,
         t]];
    kExpression = eOS M CSP / (8 Pi^2);
    transfer = (m / M) (alpha / Pi) ^ 3;

(* t=log(mu/M), so L_mu=2t. A3 is symbolic during the proof; the current
   three-loop coefficient is recorded separately as an audited reference. *)
    leadingGamma = {{0, 2}, {0, 0}};
    betaVector = leadingGamma . {dR, K};
    tauRow = {1, cTau - 2 t};
    electronRow = {A3, bSP - 2 A3 t};
    observableMatrix = {tauRow, electronRow};
    derivative = Expand[D[observableMatrix, t] + observableMatrix . leadingGamma];
    determinant = Factor[Det[observableMatrix]];
    invariantRemainder = Expand[electronRow . {dR, K} - A3 tauRow . {dR, K}];
(* dR'=dR+f K; Wilson coefficients and both observables are converted together.
   f is finite, independent of mu at the retained order. *)
    finiteMap = {{1, f}, {0, 1}};
    transformedMatrix = Expand[observableMatrix . Inverse[finiteMap]];
    counterexample = observableMatrix /. {A3 -> 1, cTau -> 0, bSP -> 1};
(* Candidate physical contact U and independent electron dipole are kept
   solely as symbolic slots. A pole audit must determine each gamma entry.
   Here dE is normalized by T3, and all slots have dipole mass dimension.
   Gamma^3=0, so the RG coefficient evolution below is exact, not truncated.
   Setting all candidate entries to zero recovers the computed tau-source log. *)
    candidateGamma = {{0, 0, gammaES, gammaEU}, {0, 0, 2, gammaTauU}, {0, 0, 0, 0}, {0, 0,
        gammaUS, 0}};
    candidateEvolution = IdentityMatrix[4] - t candidateGamma + t^2 candidateGamma . candidateGamma
         / 2;
    candidateElectronRow = Expand[{1, A3, bSP, gU} . candidateEvolution];
    candidateTauRow = Expand[{0, 1, cTau, 0} . candidateEvolution];
    candidateResidual = Expand[D[candidateElectronRow, t] + candidateElectronRow . candidateGamma
        ];
    candidateDifference = Expand[(candidateElectronRow - A3 candidateTauRow) . {dE, dR, K,
        U}];
    genericGamma = Array[gam, {5, 5}];
    genericRow = Array[amp, 5];
    genericWilson = Array[wil, 5];
    genericProductDerivative = Expand[(-genericRow . genericGamma) . genericWilson + genericRow
         . (genericGamma . genericWilson)];
(* Optional actual HV source conversion can be supplied by its separate
   amplitude stage. Its absence does not turn symbolic RG identities into
   a full source-conversion or operator-closure result. *)
    conversionFile = FileNameJoin[{out, "conversion_results.wl"}];
    conversionAvailable = FileExistsQ[conversionFile];
    conversionData =
        If[conversionAvailable,

            (* Imports: packages and retained inputs *)

            Get[conversionFile],
            Missing["NotYetComputed"]
        ];
    conversionAudit =
        If[conversionAvailable && AssociationQ[conversionData],
            <| "ResultKeys" -> Keys[conversionData
                ]|>,
            <|"Available" -> False|>
        ];
    checks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "KnownSourceBetaEqualsTwoK" -> TrueQ[FullSimplify[beta - 2 kExpression] === 0], "TwoObservableRGCancellation"
         -> derivative === ConstantArray[0, {2, 2}], "IndependentSourceRemainder" -> Expand[invariantRemainder
         - K (bSP - A3 cTau)] === 0, "FactorizationDeterminant" -> determinant === bSP - A3 cTau, "FiniteConversionKeepsBothObservables"
         -> Expand[transformedMatrix . finiteMap - observableMatrix] === ConstantArray[0, {2, 2}],
        "FiniteConversionKeepsFactorizationTest" -> Expand[Det[transformedMatrix] - determinant] ===
         0, "FiniteConversionKeepsLeadingBeta" -> Expand[finiteMap . leadingGamma . Inverse[finiteMap
        ] - leadingGamma] === ConstantArray[0, {2, 2}], "RGInvariantRankTwoCounterexample" -> Det[counterexample
        ] === 1 && Expand[D[counterexample, t] + counterexample . leadingGamma] === ConstantArray[0,
         {2, 2}], "CandidateGammaNilpotent" -> MatrixPower[candidateGamma, 3] === ConstantArray[0,
        {4, 4}], "CandidateVectorRGCancellation" -> candidateResidual === ConstantArray[0, 4], "CandidateVectorReducesToKnownSourceLog"
         -> (candidateElectronRow /. {gammaES -> 0, gammaEU -> 0, gammaTauU -> 0, gammaUS -> 0, gU
        -> 0}) === {1, A3, bSP - 2 A3 t, 0}, "ArbitraryWilsonVectorRGCancellationIdentity" -> genericProductDerivative
         === 0, "SourceCountingFourLoops" -> Exponent[rho^3 rho, rho] === 4, "HomogeneousDipoleSourceCountingFiveLoops"
         -> Exponent[rho^3 rho rho, rho] === 5, "IndependentDipoleCorrectionFourLoops" -> Exponent[
        rho^3 rho, rho] === 4, "ActualBMHVSourceConversionChecks" -> conversionAvailable && AssociationQ[
        conversionData] && TrueQ[conversionData["AllPassed"]], "ActualBMHVPoleGivesSameSourceBeta"
        -> conversionAvailable && TrueQ[FullSimplify[2 eps conversionData["PhysicalDipoleMSbarCounterterm"
        ] - beta] === 0], "ActualPhysicalBMHVSourceConversionZero" -> conversionAvailable && conversionData[
        "PhysicalH1HVMinusNDRFiniteConversion"] === 0, "ActualStaticSourceBoundaryZero" -> source["PhiStaticLimit"
        ] === 0, "ActualHomogeneousBetaTenA" -> FullSimplify[homogeneousBeta - 10 loopAlpha] === 0,
         "FreeDipoleLeadingScaleResidualAtAlpha4" -> Expand[leadingWithFullBetaDerivative - 10 loopAlpha

         (* Calculation *)

         A3 dR] === 0, "RequiredFourLoopDipoleLogRestoresRetainedOrder" -> correctedDipoleDerivative
         === 0|>;
    data =
        <|
            "Scope" -> "Exact leading-order RG and finite scheme-conversion algebra; unknown finite source matching and candidate physical mixing remain symbolic"
                ,
            "OneLoopInputScope" -> If[rgSymbolicScope, "Symbolic RG result", "Full renormalized-current result"],
            "TimeVariable" -> HoldForm[t == Log[mu / M]],
            "KDefinition" -> kExpression,
            "T3Definition" -> transfer,
            "AuditedThreeLoopReferenceCoefficient" -> three["a"],
            "ThreeLoopReferenceRecomputedInBMHVByThisStage" -> False,
            "KnownSourceBeta" -> beta,
            "LeadingBetaMatrix" -> leadingGamma,
            "ActualOneLoopHomogeneousDipoleBetaCoefficient" -> homogeneousBeta,
            "ActualFullOneLoopDipoleBeta" -> homogeneousBeta dR + beta,
            "LeadingMatchingWithFullFreeDipoleBetaResidualDividedByT3" -> leadingWithFullBetaDerivative
                ,
            "RequiredIndependentFourLoopDipoleLogDividedByT3" -> requiredDipoleLog,
            "IndependentFourLoopDipoleFiniteMatchingComputed" -> False,
            "FourLoopDipoleLogAuditTruncation" -> "The beta function acts on the tree three-loop transfer; running inserted into the new alpha*dR logarithm is beyond the retained independent alpha4*dR order and source-leading four-loop order. Its finite alpha4*dR coefficient is uncomputed."
                ,
            "StaticTauDipoleLeadingSourceOrder" -> tauRow . {dR, K},
            "ElectronDipoleLeadingSourceOrder" -> transfer electronRow . {dR, K},
            "ObservableMatrix" -> observableMatrix,
            "ScaleDerivative" -> derivative,
            "PhysicalElectronVsStaticTauRemainder" -> invariantRemainder,
            "SoleStaticTauDipoleCondition" -> HoldForm[bSP - A3 cTau == 0],
            "FiniteWilsonConversion" -> HoldForm[dRprime == dR + f K],
            "ConvertedObservableMatrix" -> transformedMatrix,
            "InvariantFactorizationDeterminant" -> determinant,
            "PhysicalStaticTauLeadingFiniteSourceConstantFromBMHVStage" ->
                If[conversionAvailable,
                    conversionData["PhysicalH1HVMinusNDRFiniteConversion"] + source["PhiStaticLimit"
                        ],
                    Missing["NotYetComputed"]
                ],
            "CalibratedStaticTauDipoleAtLeadingSourceOrder" -> dR - 2 K t,
            "CalibratedElectronVsStaticTauRemainder" -> K bSP,
            "RGCancellationDoesNotImplyRankOneCounterexample" -> counterexample,
            "CandidatePhysicalBetaMatrixNotComputed" -> candidateGamma,
            "CandidateElectronRow" -> candidateElectronRow,
            "CandidateStaticTauRow" -> candidateTauRow,
            "CandidateDifference" -> candidateDifference,
            "CandidatePhysicalMixingCalculated" -> False,
            "OffshellOperatorBasisClosureComplete" -> False,
            "FullLeadingFourLoopMatchingComplete" -> False,
            "ScaleInterpretation" -> "Additional explicit mu logarithms require compensating Wilson running and counterterms; a physical EDM cannot acquire an uncanceled scheme or renormalization-scale dependence. Finite-order residual scale dependence is of omitted orders."
                ,
            "PowerCounting" -> <|"LeadingLocalDipole" -> "three loops: T3 dR", "LeadingFourTauSource"
                 -> "four loops: T3 K, K is one-loop source size", "QEDLocalDipoleCorrectionWithIndependentDR"
                 -> "four loops: T3 alpha dR", "QEDLocalDipoleCorrectionWithDRofOrderK" -> "five loops in source counting"
                |>,
            "EOMScope" -> "Maxwell EOM maps a current into a contact with the same bar/hat and Dirac tensor structure. Hat currents map to evanescent mixed contacts, not automatically to physical contacts. Pole and finite-subtraction coefficients must be derived from the separate source/closed-trace stages."
                ,
            "OptionalActualSourceConversionInput" -> conversionAudit,
            "PrimaryMethodSources" -> {"https://arxiv.org/abs/hep-ph/9412375", "https://arxiv.org/abs/2004.14398",
                 "https://feyncalc.github.io/FeynCalcBook/Extra/Gamma5.html"},
            "Checks" -> checks,
            "AllPassed" -> And @@ Values[checks],
            "WolframVersion" -> $Version|>;
    (* Exports: computed records *)

    Put[data, FileNameJoin[{out, "rg_audit.wl"}]];

    (* Calculation *)

    (* Exports: computed records *)

    json =
        Association @
            KeyValueMap[
                Function[{key, value},
                    key ->
                        If[MemberQ[{"Checks",  "PowerCounting", "OptionalActualSourceConversionInput"
                            }, key] || StringQ[value] || BooleanQ[value] || IntegerQ[value] || key === "PrimaryMethodSources",

                            value,
                            ToString[value, InputForm]
                        ]
                ],
                data
            ];

    Export[FileNameJoin[{out, "rg_checks.json"}], json, "RawJSON"];
    Print["Leading RG checks ", Count[Values[checks], True], "/", Length[checks]];
    Print["Physical factorization condition: ", determinant, " == 0"];
    Print["Candidate full-vector source coefficient: ", candidateElectronRow[[3]]];
    If[!data["AllPassed"],
        Print[Select[checks, Not[TrueQ[#]]&]];
        Exit[2]
    ];
];
