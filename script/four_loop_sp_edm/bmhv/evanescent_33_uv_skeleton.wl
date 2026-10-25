(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Regulator-consistent Gamma33 UV/R* skeleton. The actual hard p-block
   is multiplied by the full-epsilon massless soft triangle. The massive
   E3 cograph may be used only together with its matched bare mixed
   difference; replacing the cutoff cograph alone changes the finite term. *)

ClearAll["Global`*"];

s33Root = Nest[DirectoryName, $InputFileName, 4];

s33Out = FileNameJoin[{s33Root, "numer_out", "four_loop_sp_edm", "bmhv"}];

(* Imports: packages and retained inputs *)

s33Hard = Get[FileNameJoin[{s33Out, "trace_33_pblock_fast_integrated.wl"}]];

s33Soft = Get[FileNameJoin[{s33Out, "massless_soft_triangle.wl"}]];

s33UVCograph = Get[FileNameJoin[{s33Out, "mixed_feedback_uv_kernel.wl"}]];

s33Massive = Get[FileNameJoin[{s33Out, "mixed_feedback_all_eps.wl"}]];

s33Source = Get[FileNameJoin[{s33Out, "mixed_contact.wl"}]];

s33Phase = Get[FileNameJoin[{s33Out, "evan13_phase.wl"}]];

(* The optional fast/standard tensor diagnostic is separate from this assembly. *)

(* Calculation *)

s33A = s33Hard["ExactGammaExpression"] / I;

s33U = s33Soft["UniversalUnitVirtualityFactor"];

s33GUV = s33UVCograph["ExactUVOutgoingCograph"] /. lm -> Lmu;

s33GMassive = FullSimplify[s33Massive["ExactOutgoingDipoleCoefficient"] /. muScale^2 / M^2
    -> Exp[Lmu], Assumptions -> Element[Lmu, Reals]];

s33Delta = FullSimplify[Series[s33GMassive - s33GUV, {eps, 0, 2}], Assumptions -> Element[Lmu,
     Reals]];

s33LocalCT = FullSimplify[s33Source["MixedE3MSbarCountertermFromThisSubgraph"] / (eOS^4 CSP
     / (16 Pi^2) ^ 2)];

(* The original six ordered size2 subsets of the four external photons
   group into three complementary pairs. Each pair is -Tr P{H_I,H_J}.
   Both gamma5 positions are retained; no finite-D4 Fierz half is used. *)

s33Photons = Range[0, 3];
s33Subsets = Subsets[s33Photons, {2}];

s33Groups =
    Table[
        With[{left = {0, j}},
            <|"MeasurementBranch" -> left, "OtherBranch" -> Complement[s33Photons, left], "OriginalOrderedSubsets"
                 -> {left, Complement[s33Photons, left]}, "GroupWeight" -> 1, "ClosedTrace" -> "-Tr[(i gamma5){H_measurement,H_other}]"
                |>
        ],
        {j, 1, 3}
    ];

s33PortPhase = Coefficient[s33Phase["NormalizedSourceMatching"], RR];

s33Norm = Total[Lookup[s33Groups, "GroupWeight"]] s33PortPhase;

s33HardExact = s33Norm Exp[EulerGamma eps + 4 eps Lmu] / Gamma[2 - eps] s33A s33U / (4 eps);

s33UVForest = s33LocalCT s33GUV / 128;

s33MassiveForest = s33LocalCT s33GMassive / 128;

s33BareMixedDifference = -s33LocalCT (s33GMassive - s33GUV) / 128;

s33RegConsistent = s33HardExact + s33MassiveForest + s33BareMixedDifference;

s33Series = FullSimplify[Series[s33RegConsistent, {eps, 0, 0}], Assumptions -> Element[Lmu,
     Reals]];

s33HardSeries = FullSimplify[Series[s33HardExact, {eps, 0, 0}], Assumptions -> Element[Lmu,
     Reals]];

s33UVForestSeries = FullSimplify[Series[s33UVForest, {eps, 0, 0}], Assumptions -> Element[Lmu,
     Reals]];

s33DeltaBareFinite = FullSimplify[SeriesCoefficient[Series[s33BareMixedDifference, {eps, 0,
     0}], 0], Assumptions -> Element[Lmu, Reals]];

s33DeltaForestFinite = FullSimplify[SeriesCoefficient[Series[s33MassiveForest - s33UVForest,
     {eps, 0, 0}], 0], Assumptions -> Element[Lmu, Reals]];

s33Pole = FullSimplify[SeriesCoefficient[s33Series, -1]];

s33Finite = FullSimplify[SeriesCoefficient[s33Series, 0]];

s33GammaMS = -8 s33Pole;

s33Checks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "ActualHardPBlockChecksPassed"
     -> And @@ Values[s33Hard["Checks"]], "AllEpsilonSoftTriangleChecksPassed" -> And @@ Values[
    s33Soft["Checks"]], "ActualCutoffCographChecksPassed" -> And @@ Values[s33UVCograph["Checks"
    ]], "ActualMassiveCographChecksPassed" -> TrueQ[s33Massive["AllPassed"]], "UniformWickFunctionalPhaseChecked"
     -> TrueQ[s33Phase["AllPassed"]], "AllSixOrderedTwoPlusTwoPartitionsRetained" -> Sort[Flatten[
    Lookup[s33Groups, "OriginalOrderedSubsets"], 1]] === Sort[s33Subsets], "ThreeRawSymmetricTraceGroupsNoFierzHalf"
     -> Length[s33Groups] === 3 && Total[Lookup[s33Groups, "GroupWeight"]] === 3, "ActualPhysicalNormalizationThreeOver64"
     -> s33Norm === 3/64, "SourceMixedCountertermOneOverFourEpsilon" -> s33LocalCT === 1 / (4 eps
    ), "MassiveMinusCutoffCographStartsAtEpsilon" -> SeriesCoefficient[s33Delta, 0] === 0, "BareMixedDifferenceFinitePlusThreeSixteenths"
     -> s33DeltaBareFinite === 3/16, "ForestDifferenceFiniteMinusThreeSixteenths" -> s33DeltaForestFinite
     === -3/16, "MatchedDifferenceCancellation" -> TrueQ[FullSimplify[s33RegConsistent - s33HardExact
     - s33UVForest] === 0], "CandidatePhysicalRPrimePoleThreeOver128" -> s33Pole === 3/128, "CandidateFiniteIndependentOfScale"
     -> FreeQ[s33Finite, Lmu], "CandidateFiniteExactConstants" -> s33Finite === (-193 + 48 Zeta[
    3]) / 1152, "CandidateDirectMSBetaMinusThreeSixteenths" -> s33GammaMS === -3/16|>;

s33Result = <|"Scope" -> "Actual Gamma33 all-hard plus regulator-consistent E3 UV-forest skeleton; signed full endpoint certification remains separate",
     "LogConvention" -> "Lmu=log(mu²/M²); common radial cut K_E²/M²>=1", "AllOrderedPhotonPartitions"
     -> s33Subsets, "ComplementaryWickTraceGroups" -> s33Groups, "UniformSourcePortPhase" -> s33PortPhase,
     "PhysicalAllPortNormalization" -> s33Norm, "AllEpsilonHardPBlock" -> s33A, "AllEpsilonMasslessSoftTriangle"
     -> s33U, "AllHardRadialExponent" -> 4 eps, "AllHardExact" -> s33HardExact, "AllHardLaurent"
     -> s33HardSeries, "E3CutoffCographAllEpsilon" -> s33GUV, "E3MassiveCographAllEpsilon" -> s33GMassive,
     "MassiveMinusCutoffCographLaurent" -> s33Delta, "CutoffE3ForestLaurent" -> s33UVForestSeries,
     "MassiveE3ForestExact" -> s33MassiveForest, "MatchedBareMixedDifferenceExactToRelevantOrder"
     -> s33BareMixedDifference, "BareMixedDifferenceFinite" -> s33DeltaBareFinite, "ForestDifferenceFinite"
     -> s33DeltaForestFinite, "RegulatorConsistentCandidateRPrimeLaurent" -> s33Series, "CandidatePhysicalRPrimePole"
     -> s33Pole, "CandidateMSFiniteGamma33" -> s33Finite, "CandidateDirectMSBetaPerP4" -> s33GammaMS,
     "DifferenceCancellationScope" -> "The inner SP->E3 local UV pole multiplies the UV-finite massive-minus-cutoff cograph difference. The corresponding source counterterm has opposite sign. Since the cograph difference starts at eps, their finite contributions cancel; finite inner coefficients times that difference are Oeps. Keeping only the massive forest shifts the finite answer by-3/16 and is inconsistent.",
     "FullSignedEndpointAssignmentAudited" -> False, "CompleteGamma33RSubtraction" -> False, "CompleteFourLoopMatching"
     -> False, "Checks" -> s33Checks, "AllPassed" -> And @@ Values[s33Checks] |>;

(* Exports: computed records *)

Put[s33Result, FileNameJoin[{s33Out, "evan33_uv_skeleton.wl"}]];

Export[FileNameJoin[{s33Out, "evan33_uv_skeleton_checks.json"}], <|"Scope" -> s33Result["Scope"
    ], "Checks" -> s33Checks, "AllPassed" -> And @@ Values[s33Checks],    "FullSignedEndpointAssignmentAudited" -> False, "CompleteGamma33RSubtraction"
     -> False, "CompleteFourLoopMatching" -> False|>, "RawJSON"];

Print["EVAN33_UV_SKELETON_CHECKS=", s33Checks];

Print["EVAN33_UV_SKELETON_CANDIDATE=", s33Series];

If[!TrueQ[And @@ Values[s33Checks]],
    Exit[2]
];
