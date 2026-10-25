(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Imports: no external files. *)
(* Final static-leading BMHV evanescent-sector assembly.  This is kept
   separate from historical candidate records.  A completed result
   requires signed endpoint results as well as the forests,
   sewing phase, cutoff covariance and finite-operator conversion. *)

ClearAll["Global`*"];

emRoot = Nest[DirectoryName, $InputFileName, 4];

emOut = FileNameJoin[{emRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

emNames = {"evan13_uv_bivariate.wl", "evan33_uv_skeleton.wl", "evan_cutoff_covariance.wl",
    "evan_sewing_phase.wl", "trace_ehat_endpoint_assignment.wl", "trace_33_endpoint_assignment.wl",
     "evan13_rg_audit.wl", "trace_finite_evan_results.wl", "evan13_massless_bounds.wl"};

If[!And @@ (FileExistsQ[FileNameJoin[{emOut, #}]]& /@ emNames),
    Print["Endpoint/input records not yet all present"];
    Exit[3]
];

{em15, em33, emCov, emPhase, emEnd15, emEnd33, emRG, emZero, emMassless} = Get /@ (FileNameJoin[
    {emOut, #}]& /@ emNames);

emPrime = FullSimplify[em15["CandidateRPrimeLaurent"] + em33["RegulatorConsistentCandidateRPrimeLaurent"
    ]];

emPole2 = FullSimplify[SeriesCoefficient[emPrime, -2]];

emPole1 = FullSimplify[SeriesCoefficient[emPrime, -1]];

emOverallCT = -emPole2 / eps^2 - emPole1 / eps;

emRen = FullSimplify[emPrime + emOverallCT];

emFinite15 = FullSimplify[em15["CandidateMSFiniteGamma15"]];

emFinite33 = FullSimplify[em33["CandidateMSFiniteGamma33"]];

emFinite = FullSimplify[SeriesCoefficient[emRen, 0]];

emGammaMS = Expand[-8 emPole1];

emFiniteShift = emRG["FiniteEvanescentShiftSourceRunningPerP4"];

emGammaPhysicalZero = FullSimplify[emGammaMS + emFiniteShift];

emInputChecks[record_] :=
    AssociationQ[record["Checks"]] && And @@ (TrueQ /@ Values[record["Checks"]]);

emChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "AllActualStaticSectorInputChecksPassed"
     -> And @@ (emInputChecks /@ {em15, em33, emCov, emPhase, emEnd15, emEnd33, emRG, emZero,
     emMassless}), "Gamma15SignedEndpointCoverageComplete" -> TrueQ[emEnd15["StaticLeadingEhatEndpointAssignmentComplete"
    ]], "Gamma33SignedEndpointCoverageComplete" -> TrueQ[emEnd33["StaticLeadingGamma33EndpointAssignmentComplete"
    ]], "SourceMassiveMinusMasslessReplacementConvergent" -> TrueQ[emMassless["CompleteLeadingMasslessSourceReplacementProof"
    ]], "IndependentUniformSewingWeightThreeOver64" -> emPhase["PhysicalAllPortWeight"] === 3/64,
     "AllMatchedCographAndCommonCutTestsPassed" -> TrueQ[emCov["AllPassed"]], "Gamma44AndRSubtractedGamma26Vanish"
     -> TrueQ[emZero["Checks"]["AllSixRank4OuterRegionsConverge"]] && TrueQ[emZero["Checks"]["AllSixRSubtractedRank2Rank6OuterRegionsConverge"
    ]] && TrueQ[emZero["Checks"]["RSubtractedHatDipoleRank6FiniteLimitZero"]], "TotalPhysicalDoublePole"
     -> emPole2 === -1/576, "TotalPhysicalSinglePole" -> emPole1 === 191/6912 + Zeta[3] / 16, "MinimalPhysicalDipoleCountertermRemovesAllPoles"
     -> And @@ (SeriesCoefficient[emRen, #] === 0& /@ {-3, -2, -1}), "FiniteGamma15Exact" -> emFinite15
     === 133/41472 + Pi^4 / 960 - Zeta[3] / 12, "FiniteGamma33Exact" -> emFinite33 === (-193 +
    48 Zeta[3]) / 1152, "FiniteEvanescentSumExact" -> emFinite === -6815/41472 + Pi^4 / 960 - Zeta[
    3] / 24, "FiniteEvanescentSumScaleIndependent" -> FreeQ[emFinite, Lmu], "DirectMSPhysicalSourceBetaComputedFromSimplePole"
     -> emGammaMS === -191/864 - Zeta[3] / 2, "ComputedFiniteSchemeShiftCancelsDirectMSBeta" ->
     emGammaPhysicalZero === 0, "NestedDoublePoleRGEquationAlreadyChecked" -> emRG["ActualCanonicalDoublePoleResidual"
    ] === 0|>;

emComplete = And @@ Values[emChecks];

emResult = <|"Scope" -> "Completed leading static BMHV evanescent Gamma15/Gamma33 contributions, including actual region overlaps, source H1 and E3 forests, physical EDM MS subtraction and finite evanescent scheme conversion; ordinary barred-dipole/native physical sectors remain separate",
     "LeadingPhysicalPrefactor" -> HoldForm[P4 == eOS me CSP / (8 Pi^2) (alpha / Pi) ^ 3], "LogConvention"
     -> "Lmu=log(mu²/M²); OS e and pole masses fixed", "Gamma15RPrimeLaurentPerP4" -> em15["CandidateRPrimeLaurent"
    ], "Gamma33RPrimeLaurentPerP4" -> em33["RegulatorConsistentCandidateRPrimeLaurent"], "TotalEvanescentRPrimeLaurentPerP4"
     -> emPrime, "OverallPhysicalElectronDipoleMSCountertermPerP4" -> emOverallCT, "RenormalizedEvanescentLaurentPerP4"
     -> emRen, "FiniteGamma15PerP4" -> emFinite15, "FiniteGamma33PerP4" -> emFinite33, "FiniteGamma44PerP4"
     -> 0, "FiniteGamma26AfterH1ForestPerP4" -> 0, "FiniteTotalEvanescentPerP4" -> emFinite, "DirectMSPhysicalSourceBetaPerP4"
     -> emGammaMS, "FiniteEvanescentCoordinateShiftRunningPerP4" -> emFiniteShift, "PhysicalZeroEvanescentSchemeSourceBetaPerP4"
     -> emGammaPhysicalZero, "SchemeStatement" -> "The physical-zero scheme subtracts the computed finite Ehat and one-hat E3 matrix elements into the electron-dipole Wilson coordinate. The source ADM zero is the resulting numerical cancellation of independently computed poles and finite conversions. No massless axial or chirality zero was imposed.",
     "BoundaryStatement" -> "A physical prediction still requires matched Wilson boundary conditions. The completed evanescent source correction does not set an independent physical electron EDM Wilson coefficient to zero.",
     "StaticLeadingEvanescentMatchingComplete" -> emComplete, "CompleteLeadingPhysicalFourLoopBSP"
     -> False, "CompleteGeneralOffshellOperatorBasis" -> False, "CompleteFourLoopMatching" -> False,
     "Checks" -> emChecks, "AllPassed" -> emComplete |>;

(* Exports: computed records *)

Put[emResult, FileNameJoin[{emOut, "evan_static_matching.wl"}]];

Export[FileNameJoin[{emOut, "evan_static_matching_checks.json"}], <|"AllPassed" -> emComplete,
     "Checks" -> emChecks,   
     "StaticLeadingEvanescentMatchingComplete" -> emComplete, "CompleteLeadingPhysicalFourLoopBSP"
     -> False, "CompleteFourLoopMatching" -> False|>, "RawJSON"];

Print["EVAN_STATIC_MATCHING_CHECKS=", emChecks];

Print["EVAN_STATIC_MATCHING_FINITE=", emFinite];

Print["EVAN_STATIC_MATCHING_GAMMA_MS=", emGammaMS, "; GAMMA_PHYSICAL_ZERO=", emGammaPhysicalZero
    ];

If[!TrueQ[emComplete],
    Exit[2]
];
