(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Gamma15 two-loop SP->E3 counterterm inserted into the independently
   derived all-epsilon massive E3 two-loop cograph. This is one forest
   term, not the complete four-loop R-subtracted coefficient. *)

ClearAll["Global`*"];

efRoot = Nest[DirectoryName, $InputFileName, 4];

efOut = FileNameJoin[{efRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

(* Imports: packages and retained inputs *)

efSource = Get[FileNameJoin[{efOut, "evan13_mixed_source.wl"}]];

efFeedback = Get[FileNameJoin[{efOut, "mixed_feedback_all_eps.wl"}]];

efMixed = Get[FileNameJoin[{efOut, "mixed_forest.wl"}]];

If[!TrueQ[efSource["AllPassed"]] || !TrueQ[efFeedback["AllPassed"]] || !TrueQ[efMixed["AllPassed"
    ]],
    Print["Audited source CT and all-epsilon feedback required"];
    Exit[3]
];

(* Calculation *)

efPref = eOS^4 CSP / (16 Pi^2) ^ 2;

efCT = FullSimplify[efSource["SPToE3OneHatCountertermGamma15"] / efPref];

efG = efFeedback["ExactOutgoingDipoleCoefficient"] /. muScale -> mu;

efG = efG /. mu ^ (4 eps) / M ^ (4 eps) -> Exp[2 eps Lmu];

efG = efG /. Power[mu^2 / M^2, 2 eps] -> Exp[2 eps Lmu];

efGSeries = FullSimplify[Series[efG, {eps, 0, 2}], Assumptions -> mu > 0 && M > 0];

efExact = efCT efG / 128;

efSeries = FullSimplify[Series[efExact, {eps, 0, 0}], Assumptions -> mu > 0 && M > 0];

efPole2 = FullSimplify[SeriesCoefficient[efSeries, -2]];

efPole1 = FullSimplify[SeriesCoefficient[efSeries, -1]];

efFinite = FullSimplify[SeriesCoefficient[efSeries, 0]];

efG2 = FullSimplify[SeriesCoefficient[efGSeries, 2]];

efChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "ActualSourceCTAuditPassed"
     -> TrueQ[efSource["AllPassed"]], "ActualAllEpsilonE3CographAuditPassed" -> TrueQ[efFeedback[
    "AllPassed"]], "PhysicalE3CographFinite24" -> SeriesCoefficient[efGSeries, 0] === 24, "ActualTwoLoopDoublePoleCT"
     -> TrueQ[FullSimplify[efCT + 1 / (18 eps^2) - 1 / (108 eps)] === 0], "NormalizedDoublePoleMinusOneOver96"
     -> efPole2 === -1/96, "NormalizedSinglePole" -> TrueQ[FullSimplify[efPole1 - 5/288 + Lmu /
     48] === 0], "FiniteUsesCographEpsilonSquared" -> TrueQ[FullSimplify[efFinite - (-efG2 / 18
     + SeriesCoefficient[efGSeries, 1] / 108) / 128] === 0], "ThreeHatCographIdenticallyZero" ->
     efMixed["ThreeHatE3TwoLoopEDMFeedback"] === 0|>;

efResult = <|"Scope" -> "Actual Gamma15 SP->E3 two-loop source-counterterm insertion into the massive two-loop physical E3 cograph",
     "LogConvention" -> "Lmu=log(mu²/M²), L=-Lmu", "NormalizedSPToE3OneHatCT" -> efCT, "AllEpsilonE3Feedback"
     -> efG, "E3FeedbackThroughEpsilonSquared" -> efGSeries, "NormalizedForestExact" -> efExact,
     "NormalizedForestLaurent" -> efSeries, "DoublePole" -> efPole2, "SinglePole" -> efPole1, "Finite"
     -> efFinite, "ThreeHatCountertermCographContribution" -> 0, "NormalizationDerivation" -> "de_E3=e³ me CE3/(16π²)² G_E3. CE3_SP=e⁴ CSP/(16π²)² CT. Dividing by P4=e me CSP/(8π²)(e²/(4π²))³ gives CT*G_E3/128. No extra port/permutation factor.",
     "Outstanding" -> {"Original source-weighted Gamma15 primitive/mixed region terms", "H1 subtraction forest and any mixed overlapping forests",
     "Physical electron-dipole counterterm and full sum with Gamma33"}, "CompleteGamma15RSubtraction"
     -> False, "CompleteFourLoopMatching" -> False, "Checks" -> efChecks, "AllPassed" -> And @@
     Values[efChecks] |>;

(* Exports: computed records *)

Put[efResult, FileNameJoin[{efOut, "evan13_e3_forest.wl"}]];

Export[FileNameJoin[{efOut, "evan13_e3_forest_checks.json"}], <|"Scope" -> efResult["Scope"
    ], "Checks" -> efChecks, "AllPassed" -> And @@ Values[efChecks],    "CompleteGamma15RSubtraction" -> False, "CompleteFourLoopMatching"
     -> False|>, "RawJSON"];

Print["EVAN13_E3_FOREST_CHECKS=", efChecks];
Print["EVAN13_E3_FOREST=", efSeries];

If[!TrueQ[And @@ Values[efChecks]],
    Exit[2]
];
