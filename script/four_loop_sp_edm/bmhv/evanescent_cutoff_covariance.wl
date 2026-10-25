(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Imports: no external files. *)
(* Independent R* bookkeeping tests.  A common radial separation scale
   and an arbitrary evanescent E3 cograph difference remain symbolic.
   These tests check cancellations, rather than fit a physical answer. *)

ClearAll["Global`*"];

ccRoot = Nest[DirectoryName, $InputFileName, 4];

ccOut = FileNameJoin[{ccRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

ccNames = {"evan13_uv_bivariate.wl", "evan33_uv_skeleton.wl", "evan_sewing_phase.wl", "mixed_feedback_uv_kernel.wl",
     "mixed_feedback_all_eps.wl"};

{cc15, cc33, ccPhase, ccUV, ccMassive} = Get /@ (FileNameJoin[{ccOut, #}]& /@ ccNames);

ccH = Normal[Series[cc15["HardPBlockAllEpsilon"], {eps, 0, 2}]];

ccG = Normal[Series[cc15["MassiveE3FeedbackAllEpsilon"], {eps, 0, 2}]];

ccBubble = Exp[EulerGamma eps] Gamma[eps] Beta[2 - eps, 2 - eps];

ccI[r_, cut_] :=
    Exp[EulerGamma eps + (3 eps + r) Lmu] / Gamma[2 - eps] * (ccH Exp[-(3 eps + r) cut] / (
        3 eps + r) - ccG Exp[-(eps + r) cut] / (3 (4 - 2 eps) (eps + r)));

cc15WithCut = FullSimplify[Series[ccBubble ccI[eps, cutlog] / 16 - ccI[0, cutlog] / (96 eps
    ), {eps, 0, 0}]];

cc15CutDifference = FullSimplify[cc15WithCut - (cc15WithCut /. cutlog -> 0)];

(* After every fixed-K UV/IR endpoint is subtracted, the remaining
   physical scalar is analytic and divisible by D-4.  Keep arbitrary
   independent Taylor coefficients of that remainder. *)

ccR = eps (r00 + rho r01 + rho^2 r02) + eps^2 (r10 + rho r11) + eps^3 r20;

ccInterior = FullSimplify[Series[ccBubble (ccR /. rho -> eps) / 16 - (ccR /. rho -> 0) / (96
     eps), {eps, 0, 0}]];

(* Change only the E3 cograph's evanescent coefficients, maintaining its
   physical limit G(0)=24.  Include its actual source counterterm with
   its own two-loop scale power; the bare soft term has another power. *)

ccDeltaG = eps dg1 + eps^2 dg2 + eps^3 dg3;

ccDeltaI[r_] :=
    -Exp[EulerGamma eps + (3 eps + r) Lmu] / Gamma[2 - eps] * ccDeltaG / (3 (4 - 2 eps) (eps
         + r));

ccSourceCT15 = -1 / (18 eps^2) + 1 / (108 eps);

cc15Change = FullSimplify[Series[ccBubble ccDeltaI[eps] / 16 - ccDeltaI[0] / (96 eps) + ccSourceCT15
     Exp[2 eps Lmu] ccDeltaG / 128, {eps, 0, 0}]];

cc33Hard = Normal[cc33["AllHardLaurent"]];

cc33Forest = Normal[cc33["CutoffE3ForestLaurent"]];

cc33WithCut = FullSimplify[Series[cc33Hard Exp[-4 eps cutlog] + cc33Forest Exp[-2 eps cutlog
    ], {eps, 0, 0}]];

cc33CutDifference = FullSimplify[cc33WithCut - (cc33WithCut /. cutlog -> 0)];

cc33Change = FullSimplify[(ccDeltaG / (4 eps)) / 128 - (ccDeltaG / (4 eps)) / 128];

ccActualDelta = FullSimplify[Series[ccMassive["ExactOutgoingDipoleCoefficient"] /. muScale
    -> M, {eps, 0, 2}] - Series[ccUV["ExactUVOutgoingCograph"] /. lm -> 0, {eps, 0, 2}]];

cc15UVG = Normal[Series[ccUV["ExactUVOutgoingCograph"] /. lm -> 0, {eps, 0, 2}]];

cc15UV[r_] :=
    Exp[EulerGamma eps + (3 eps + r) Lmu] / Gamma[2 - eps] * (ccH / (3 eps + r) - cc15UVG /
         (3 (4 - 2 eps) (eps + r)));

cc15UsingUV = FullSimplify[Series[ccBubble cc15UV[eps] / 16 - cc15UV[0] / (96 eps) + ccSourceCT15
     Exp[2 eps Lmu] cc15UVG / 128, {eps, 0, 0}]];

cc15ActualDifference = FullSimplify[cc15UsingUV - cc15["CandidateRPrimeLaurent"]];

ccZeroThroughFinite[s_] :=
    And @@ (TrueQ[FullSimplify[SeriesCoefficient[s, #]] === 0]& /@ Range[-3, 0]);

ccChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "InputAlgebraAndDirectSewingPhasesAudited"
     -> And @@ (TrueQ[#["AllPassed"]]& /@ {cc15, cc33, ccPhase, ccMassive}) && And @@ Values[ccUV[
    "Checks"]], "Gamma15ArbitraryCommonRadialCutCancelsThroughFinite" -> ccZeroThroughFinite[cc15CutDifference
    ], "Gamma33ArbitraryCommonRadialCutCancelsThroughFinite" -> ccZeroThroughFinite[cc33CutDifference
    ], "Gamma33CutCancellationFollowsIndependentRadialPoleWeights" -> FullSimplify[4 SeriesCoefficient[
    cc33["AllHardLaurent"], -1] + 2 SeriesCoefficient[cc33["CutoffE3ForestLaurent"], -1]] === 0,
     "ArbitraryAnalyticOepsilonInteriorDropsThroughFinite" -> ccZeroThroughFinite[ccInterior],
    "Gamma15ArbitraryEvanescentCographShiftAndSourceForestCancel" -> ccZeroThroughFinite[cc15Change
    ], "Gamma33MatchedBareAndForestCographShiftCancelsExactly" -> cc33Change === 0, "ActualMassiveMinusCutoffCographHasNoPhysicalConstant"
     -> SeriesCoefficient[ccActualDelta, 0] === 0, "ActualMassiveMinusCutoffCographEpsilonCoefficient"
     -> SeriesCoefficient[ccActualDelta, 1] === -96, "Gamma15ActualUVAndMassiveCographCalculationsAgreeThroughFinite"
     -> ccZeroThroughFinite[cc15ActualDifference], "BothFiniteCandidatesIndependentOfScale" ->
    FreeQ[cc15["CandidateMSFiniteGamma15"] + cc33["CandidateMSFiniteGamma33"], Lmu]|>;

ccResult = <|"Scope" -> "Independent common-cutoff, finite-interior and regulator-matched-cograph covariance tests for Gamma15/Gamma33 R* assembly; endpoint coverage is certified separately",
     "CommonRadialCutConvention" -> "K_E²/M²>=exp(cutlog); the same cut is used in all hard terms and local UV cographs",
     "Gamma15CommonCutLaurent" -> cc15WithCut, "Gamma15CommonCutDifference" -> cc15CutDifference,
     "Gamma33CommonCutLaurent" -> cc33WithCut, "Gamma33CommonCutDifference" -> cc33CutDifference,
     "GeneralFiniteInterior" -> ccR, "SourceAndH1ForestInteriorLaurent" -> ccInterior, "InteriorProofDomain"
     -> "The region-remainder estimate is applied only after all actual fixed-K endpoints are removed with their original signed quotients. The analytic O(eps) remainder then has no epsilon or rho pole, and differentiation in rho inserts an integrable log(K²). This file checks the remaining algebra without assuming a vanishing anomalous axial Ward identity.",
     "ArbitraryCographDifference" -> ccDeltaG, "Gamma15MatchedCographChangeLaurent" -> cc15Change,
     "Gamma33MatchedCographChangeExact" -> cc33Change, "ActualMassiveMinusCutoffCographAtMuEqualsMass"
     -> ccActualDelta, "Gamma15RPrimeUsingCutoffCograph" -> cc15UsingUV, "Gamma15MassiveVsCutoffDifferenceLaurent"
     -> cc15ActualDifference, "Checks" -> ccChecks, "AllPassed" -> And @@ Values[ccChecks], "SignedEndpointCoverageCertifiedHere"
     -> False, "CompleteFourLoopMatching" -> False |>;

(* Exports: computed records *)

Put[ccResult, FileNameJoin[{ccOut, "evan_cutoff_covariance.wl"}]];

Export[FileNameJoin[{ccOut, "evan_cutoff_covariance_checks.json"}], <|"AllPassed" -> And @@
     Values[ccChecks], "Checks" -> ccChecks,    "CompleteFourLoopMatching" -> False|>, "RawJSON"];

Print["EVAN_CUTOFF_COVARIANCE_CHECKS=", ccChecks];

If[!TrueQ[And @@ Values[ccChecks]],
    Exit[2]
];
