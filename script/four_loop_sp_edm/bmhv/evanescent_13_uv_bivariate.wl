(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Bivariate UV singular part of the source-weighted Ehat matrix.
   epsilon and the analytic h² weight rho remain independent until the
   H1 subtraction is formed. The hard massless p-block and massive mixed
   E3 cograph are actual independent outputs. An explicit signed R*
   endpoint assignment is still required before the finite candidate is
   labeled complete physical Gamma15 matching. *)

ClearAll["Global`*"];

ubRoot = Nest[DirectoryName, $InputFileName, 4];

ubOut = FileNameJoin[{ubRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

(* Imports: packages and retained inputs *)

ubHard = Get[FileNameJoin[{ubOut, "trace_ehat_pblock_integrated.wl"}]];

ubFeedback = Get[FileNameJoin[{ubOut, "mixed_feedback_all_eps.wl"}]];

ubEhat = Get[FileNameJoin[{ubOut, "trace_ehat_integrated.wl"}]];

ubSource = Get[FileNameJoin[{ubOut, "evan13_mixed_source.wl"}]];

ubE3Forest = Get[FileNameJoin[{ubOut, "evan13_e3_forest.wl"}]];

ubH1Forest = Get[FileNameJoin[{ubOut, "evan13_h1_forest.wl"}]];

(* Calculation *)

ubHExact = ubHard["ExactGammaExpression"] / I;

ubHSeries = ubHard["CombinedPhysicalOutgoingSeries"] / I;

ubH = Normal[ubHSeries];

ubGExact = FullSimplify[ubFeedback["ExactOutgoingDipoleCoefficient"] /. muScale -> M];

ubG = Normal[Series[ubGExact, {eps, 0, 2}]];

ubOuter = Exp[EulerGamma eps + (3 eps + rho) Lmu] / Gamma[2 - eps];

ubSoft = -ubGExact / (3 (4 - 2 eps));

ubIExact = ubOuter (ubHExact / (3 eps + rho) + ubSoft / (eps + rho));

ubIBivariate = ubOuter (ubH / (3 eps + rho) - ubG / (3 (4 - 2 eps) (eps + rho)));

ubI0 = FullSimplify[Series[ubIBivariate /. rho -> 0, {eps, 0, 1}]];

ubIShift = FullSimplify[Series[ubIBivariate /. rho -> eps, {eps, 0, 1}]];

ubH1Ren = FullSimplify[Series[Exp[EulerGamma eps] Gamma[eps] Beta[2 - eps, 2 - eps] ubIShift
     / 16 - ubI0 / (96 eps), {eps, 0, 0}]];

ubFullRPrime = FullSimplify[ubH1Ren + ubE3Forest["NormalizedForestLaurent"]];

ubPoles = Association @ Table[ToString[n] -> FullSimplify[SeriesCoefficient[ubFullRPrime, n
    ]], {n, {-2, -1}}];

ubFinite = FullSimplify[SeriesCoefficient[ubFullRPrime, 0]];

ubBareEH = ubEhat["RawMassPlusTwiceMomentumSeries"] /. L -> -Lmu;

ubEHMatch = And @@ Table[FullSimplify[SeriesCoefficient[ubI0, n] - SeriesCoefficient[ubBareEH,
     n]] === 0, {n, {-1, 0}}];

ubH1ActualFinite = ubH1Forest["FiniteCoefficient"] /. L -> -Lmu;

ubH1UVFinite = FullSimplify[SeriesCoefficient[-ubI0 / (96 eps), 0]];

ubFiniteInterior = FullSimplify[SeriesCoefficient[ubBareEH, 1] - SeriesCoefficient[ubI0, 1]
    ];

ubChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "ActualMasslessPBlockGammaAuditPassed"
     -> And @@ Values[ubHard["Checks"]], "ActualMassiveE3AllEpsilonAuditPassed" -> TrueQ[ubFeedback[
    "AllPassed"]], "ActualNestedSourceCountertermAuditPassed" -> TrueQ[ubSource["AllPassed"]],
    "ActualE3DoublePoleForestAuditPassed" -> TrueQ[ubE3Forest["AllPassed"]], "HardEpsilonZeroTwo"
     -> SeriesCoefficient[ubHSeries, 0] === 2, "SoftEpsilonZeroMinusTwo" -> FullSimplify[ubSoft
     /. eps -> 0] === -2, "FixedHPhysicalD4TraceCancellation" -> FullSimplify[SeriesCoefficient[
    ubHSeries, 0] + (ubSoft /. eps -> 0)] === 0, "BivariateZeroWeightReproducesIndependentEhatPoleAndFinite"
     -> ubEHMatch, "AfterE3ForestDoublePoleMinusOneOver576" -> ubPoles["-2"] === -1/576, "EpsilonOneInteriorDifferenceTracked"
     -> FullSimplify[ubH1ActualFinite - ubH1UVFinite + ubFiniteInterior / 96] === 0, "RhoKeptIndependentInExactSingularFunction"
     -> !FreeQ[ubIExact, rho] && FreeQ[ubIExact, rho -> eps]|>;

ubResult = <|"Scope" -> "Bivariate UV singular-part construction and algebraic Gamma15 finite candidate; signed single/overlap R* endpoint assignment is not yet certified",
     "LogConvention" -> "Lmu=log(mu²/M²)", "PhysicalLeadingPrefactor" -> HoldForm[P4 == eOS me
    CSP / (8 Pi^2) (alpha / Pi) ^ 3], "HardPBlockAllEpsilon" -> ubHExact, "MassiveE3FeedbackAllEpsilon"
     -> ubGExact, "SoftEndpointCoefficientAllEpsilon" -> ubSoft, "SoftEndpointNormalization" ->
     "Onehat EH->E3 box2/(3D) times de_E3=e³meCE3/l²*G, divided by de_EH=−2 e⁶CEme/l³*EM, gives−G/(3D). Both electron attachments and tau attachments are already in the box normalization.",
     "OuterRadialNormalization" -> ubOuter, "BivariateSingularMatrixExact" -> ubIExact, "ZeroWeightSingularMatrixLaurent"
     -> ubI0, "ShiftedWeightSingularMatrixLaurent" -> ubIShift, "OriginalPlusH1ForestSingularLaurent"
     -> ubH1Ren, "E3SourceForestLaurent" -> ubE3Forest["NormalizedForestLaurent"], "CandidateRPrimeLaurent"
     -> ubFullRPrime, "CandidatePhysicalDipolePoles" -> ubPoles, "CandidateMSFiniteGamma15" ->
    ubFinite, "ActualEhatEpsilonOneMinusSingularApproximation" -> ubFiniteInterior, "ActualH1ForestFiniteMinusSingularApproximation"
     -> ubH1ActualFinite - ubH1UVFinite, "InteriorCancellationRequired" -> "At fixed h all massive raw Ehat UV/IR subregions converge and its physical scalar is O(eps). After subtraction of the complete hard and massive soft asymptotics, a UV-finite remainder R(eps,rho)=eps*r0+eps*rho*r1+... cancels from [Cmassless*I(rho=eps)+H1CT*I(rho=0)] at finite order. This statement needs the signed R* endpoint inventory: no unassigned angular IR pole may be silently dropped.",
     "FullRStarEndpointAssignmentAudited" -> False, "CompleteGamma15RSubtraction" -> False, "CompleteFourLoopMatching"
     -> False, "Checks" -> ubChecks, "AllPassed" -> And @@ Values[ubChecks] |>;

(* Exports: computed records *)

Put[ubResult, FileNameJoin[{ubOut, "evan13_uv_bivariate.wl"}]];

Export[FileNameJoin[{ubOut, "evan13_uv_bivariate_checks.json"}], <|"Scope" -> ubResult["Scope"
    ], "Checks" -> ubChecks, "AllPassed" -> And @@ Values[ubChecks],    "FullRStarEndpointAssignmentAudited" -> False, "CompleteGamma15RSubtraction"
     -> False, "CompleteFourLoopMatching" -> False|>, "RawJSON"];

Print["EVAN13_UV_BIVARIATE_CHECKS=", ubChecks];

Print["EVAN13_UV_BIVARIATE_CANDIDATE=", ubFullRPrime];

If[!TrueQ[And @@ Values[ubChecks]],
    Exit[2]
];
