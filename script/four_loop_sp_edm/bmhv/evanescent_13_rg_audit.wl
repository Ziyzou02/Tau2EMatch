(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Actual Ehat R' pole/finite and the Gamma15 nested physical dipole
   double-pole equation. Gamma33's global MS beta remains symbolic until
   its own R* certification; no chirality-zero condition is imposed. *)

ClearAll["Global`*"];

raRoot = Nest[DirectoryName, $InputFileName, 4];

raOut = FileNameJoin[{raRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

(* Imports: packages and retained inputs *)

raEH = Get[FileNameJoin[{raOut, "trace_ehat_integrated.wl"}]];

raE3 = Get[FileNameJoin[{raOut, "mixed_feedback_all_eps.wl"}]];

raMixed = Get[FileNameJoin[{raOut, "mixed_forest.wl"}]];

raSource = Get[FileNameJoin[{raOut, "evan13_subloop.wl"}]];

raSP3 = Get[FileNameJoin[{raOut, "evan13_mixed_source.wl"}]];

raSP33 = Get[FileNameJoin[{raOut, "mixed_contact.wl"}]];

raUV = Get[FileNameJoin[{raOut, "evan13_uv_bivariate.wl"}]];

(* Calculation *)

raG = raE3["ExactOutgoingDipoleCoefficient"] /. muScale -> mu;

raG = raG /. Power[mu^2 / M^2, 2 eps] -> Exp[2 eps Lmu];

raEM = raEH["RawMassPlusTwiceMomentumSeries"] /. L -> -Lmu;

raBoxCTRatio = FullSimplify[raMixed["EhatToE3OneHatCounterterm"] / (eOS^3 CE / (16 Pi^2))];

raEHPrime = FullSimplify[Series[-2 raEM + raBoxCTRatio raG, {eps, 0, 0}]];

raEHPhysicalCT = -FullSimplify[SeriesCoefficient[raEHPrime, -1]] / eps;

raEHFinite = FullSimplify[SeriesCoefficient[raEHPrime, 0]];

raP4OverNative = 128;

raSPPhysicalDoubleCT = -raUV["CandidatePhysicalDipolePoles"]["-2"] raP4OverNative;

raBetaCE = FullSimplify[raSource["EhatSourceBeta"] / (eOS CSP / (16 Pi^2))];

raNestedResidual = FullSimplify[-8 raSPPhysicalDoubleCT + raBetaCE Coefficient[raEHPhysicalCT,
     eps, -1]];

raGamma15 = -8 raUV["CandidatePhysicalDipolePoles"]["-1"];

raBetaSP3 = FullSimplify[(raSP3["SPToE3OneHatBetaGamma15"] + raSP33["MixedE3BetaContributionFromThisSubgraph"
    ]) / (eOS^4 CSP / (16 Pi^2) ^ 2)];

raRunningFiniteShift = FullSimplify[(raBetaCE raEHFinite + raBetaSP3 raE3["Finite"]) / 128];

raGammaDG = FullSimplify[gammaSP33 + raGamma15 + raRunningFiniteShift];

raChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "ActualSourceAuditPassed"
     -> TrueQ[raSP3["AllPassed"]], "ActualEhatMixedForestAuditPassed" -> TrueQ[raMixed["AllPassed"
    ]], "ActualBivariateAlgebraAuditPassed" -> TrueQ[raUV["AllPassed"]], "EhatRPrimePhysicalPole"
     -> FullSimplify[SeriesCoefficient[raEHPrime, -1]] === -4/3, "EhatRPrimeFiniteIndependentOfScale"
     -> raEHFinite === 23/9 + 48 Zeta[3], "Gamma15NativeDoubleCountertermTwoNinths" -> raSPPhysicalDoubleCT
     === 2/9, "NestedCanonicalEightEpsilonPoleConsistency" -> raNestedResidual === 0, "Gamma15DirectMSBeta"
     -> FullSimplify[raGamma15 + 29/864 + Zeta[3] / 2] === 0, "TotalActualSPToOneHatE3Beta" ->
    raBetaSP3 === 28/27, "ComputedFiniteEvanescentShiftRunning" -> raRunningFiniteShift === 191
    /864 + Zeta[3] / 2, "Gamma33BetaStillSymbolic" -> raGammaDG === gammaSP33 + 3/16|>;

raResult = <|"Scope" -> "Actual Gamma15 nested physical electron-dipole double-pole RG equation and explicit finite-evanescent scheme-shift running; Gamma33 completion remains conditional",
     "EhatRPrimeDipolePerNativePrefactor" -> raEHPrime, "EhatNativePrefactor" -> HoldForm[eOS^6
     me CE / (16 Pi^2) ^ 3], "EhatGlobalPhysicalDipoleMSCountertermPerNativePrefactor" -> raEHPhysicalCT,
     "EhatPhysicalFiniteConversion" -> raEHFinite, "SourcePhysicalPrefactorOverNative" -> raP4OverNative,
     "Gamma15NativeDoublePhysicalCounterterm" -> raSPPhysicalDoubleCT, "CEBetaPerECOverLoop" ->
     raBetaCE, "CanonicalDoublePoleEquation" -> HoldForm[-8 aSP22 + (4/3) aE1 == 0], "ActualCanonicalDoublePoleResidual"
     -> raNestedResidual, "Gamma15DirectPhysicalMSBetaPerP4" -> raGamma15, "ActualTotalSPToOneHatE3BetaPerE4COverLoopSquare"
     -> raBetaSP3, "FiniteEvanescentShiftSourceRunningPerP4" -> raRunningFiniteShift, "PhysicalZeroEvanescentSchemeSourceBetaWithUncomputedGamma33"
     -> raGammaDG, "ConditionalCancellation" -> "If the independently R*-certified Gamma33 global MS beta is -3/16, the physical-zero evanescent scheme source beta is0 by these computed numbers. This zero was not used to determine a source counterterm, a trace, a finite integral or an axial Ward restoration.",
     "Gamma15RStarEndpointAssignmentCertified" -> False, "Gamma33RStarEndpointAssignmentCertified"
     -> False, "CompleteFourLoopMatching" -> False, "Checks" -> raChecks, "AllPassed" -> And @@
     Values[raChecks] |>;

(* Exports: computed records *)

Put[raResult, FileNameJoin[{raOut, "evan13_rg_audit.wl"}]];

Export[FileNameJoin[{raOut, "evan13_rg_audit_checks.json"}], <|"Scope" -> raResult["Scope"],
     "Checks" -> raChecks, "AllPassed" -> And @@ Values[raChecks],    "CompleteFourLoopMatching" -> False|>, "RawJSON"];

Print["EVAN13_RG_AUDIT_CHECKS=", raChecks];

Print["EVAN13_RG_EH_PRIME=", raEHPrime];
Print["EVAN13_RG_GAMMA_DG=", raGammaDG];

If[!TrueQ[And @@ Values[raChecks]],
    Exit[2]
];
