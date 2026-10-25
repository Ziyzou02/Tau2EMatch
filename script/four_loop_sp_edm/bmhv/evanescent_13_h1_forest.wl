(* Imports and exports are marked at their execution points; no statement is reordered. *)

(* Imports: packages and retained inputs *)

(* Exact H1-local-counterterm forest contribution to Gamma15.
   The remaining Ehat matrix is bare: its own E3 forests and the weighted
   four-loop original graph must still be combined before physical matching. *)

ClearAll["Global`*"];

(* Calculation *)

f13Root = Nest[DirectoryName, $InputFileName, 4];

f13Out = FileNameJoin[{f13Root, "numer_out", "four_loop_sp_edm", "bmhv"}];

f13EHPath = FileNameJoin[{f13Out, "trace_ehat_integrated.wl"}];

(* Imports: packages and retained inputs *)

f13EH = Get[f13EHPath];

f13Inventory = Get[FileNameJoin[{f13Out, "trace_ehat_inventory.wl"}]];

f13Source = Get[FileNameJoin[{f13Out, "evan13_subloop.wl"}]];

f13Phase = Get[FileNameJoin[{f13Out, "evan13_phase.wl"}]];

(* Calculation *)

f13CEScale = 2 eOS CSP / (16 Pi^2);

f13CECT = f13Source["EhatCounterterm"];

f13CTRatio = FullSimplify[f13CECT / f13CEScale];

f13BareEhatTransfer = f13EH["BareTransferPerMeCEAlphaPiCubed"];

f13ForestSeries = Series[f13CTRatio f13BareEhatTransfer, {eps, 0, 0}];

f13ForestExact = f13CTRatio (-f13EH["ExactGammaExpression"] / 32);

f13Pole2 = FullSimplify[SeriesCoefficient[f13ForestSeries, -2]];

f13Pole1 = FullSimplify[SeriesCoefficient[f13ForestSeries, -1]];

f13Finite = FullSimplify[SeriesCoefficient[f13ForestSeries, 0]];

f13ExpectedPole2 = 1/72;

f13ExpectedPole1 = -31/1728 - L / 24 + Zeta[3] / 4;

f13ExpectedFinite = -683/10368 + 31 L / 576 + L^2 / 16 + Pi^2 / 288 - Pi^4 / 80 + (47/72 -
    3 L / 4) Zeta[3];

f13Checks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"],  "AllEighteenMixedContactContributions" -> f13Inventory["PhysicalContributionCount"
    ] === 18, "H1CountertermNormalizedByActualEhatOperator" -> f13CTRatio === 1 / (3 eps), "LocalH1SourcePhaseAlreadyAudited"
     -> TrueQ[f13Phase["AllPassed"]], "CountertermDoublePole" -> f13Pole2 === f13ExpectedPole2,
     "CountertermSinglePole" -> FullSimplify[f13Pole1 - f13ExpectedPole1] === 0, "CountertermFiniteUsesEhatEpsilonCoefficient"
     -> FullSimplify[f13Finite + f13EH["EpsilonCoefficient"] / 96] === 0, "CountertermFiniteExactConstants"
     -> FullSimplify[f13Finite - f13ExpectedFinite] === 0|>;

f13Result = <|"Scope" -> "Actual complete H1-local-counterterm insertion into the bare three-loop Ehat matrix, including all18 physical mixed-contact sewing contributions; this is one forest term",
     "LogConvention" -> "L=log(M^2/mu^2); Lmu=-L", "SourceEhatScale" -> f13CEScale, "SourceEhatMSCounterterm"
     -> f13CECT, "NormalizedCountertermRatio" -> f13CTRatio, "PhysicalLeadingPrefactor" -> HoldForm[
    P4 == eOS me CSP / (8 Pi^2) (alpha / Pi) ^ 3], "NormalizedCountertermExactGamma" -> f13ForestExact,
     "NormalizedCountertermLaurent" -> f13ForestSeries, "DoublePole" -> f13Pole2, "SinglePole"
    -> f13Pole1, "FiniteCoefficient" -> f13Finite, "FiniteInMuOverMassLog" -> FullSimplify[f13Finite
     /. L -> -Lmu], "WeightCalibration" -> "CE_eff=2eCSP/(16pi²)*C_H1. Ehat matrix de=me CE(alpha/pi)^3[-EM/32]; thus F15_H1CT=-EM/(96eps). Full18 mixed-current contributions already include source-port/identical-photon weights; no extra3 or1/6.",
     "OutstandingForests" -> {"R-subtract the Ehat matrix's mixed E3 subdivergences", "Compute the original weighted Gamma15 graph",
     "Combine Gamma15,Gamma33 and all local physical electron-dipole counterterms"}, "CompleteGamma15RSubtraction"
     -> False, "CompleteFourLoopMatching" -> False, "Checks" -> f13Checks, "AllPassed" -> And @@
     Values[f13Checks]|>;

(* Exports: computed records *)

Put[f13Result, FileNameJoin[{f13Out, "evan13_h1_forest.wl"}]];

Export[FileNameJoin[{f13Out, "evan13_h1_forest_checks.json"}], <|"Scope" -> f13Result["Scope"
    ], "Checks" -> f13Checks, "AllPassed" -> And @@ Values[f13Checks],  
      "WolframVersion" -> $Version, "CompleteGamma15RSubtraction" -> False, "CompleteFourLoopMatching"
     -> False|>, "RawJSON"];

Print["EVAN13_H1_FOREST_CHECKS=", f13Checks];

Print["EVAN13_H1_FOREST_POLES=", {f13Pole2, f13Pole1}];

Print["EVAN13_H1_FOREST_FINITE=", f13Finite];

If[!TrueQ[And @@ Values[f13Checks]],
    Exit[2]
];
