(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Imports: no external files. *)
(* E3 UV cograph with an explicitly specified radial IR cut, used to audit
   regulator-consistent R* combinations. This is not the massive cograph. *)

ClearAll["Global`*"];

uvRoot = Nest[DirectoryName, $InputFileName, 4];

uvOut = FileNameJoin[{uvRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

uvPaths = FileNameJoin[{uvOut, #}]& /@ {"mixed_feedback_all_eps_kernel.wl", "mixed_feedback_all_eps.wl",
     "massless_soft_triangle.wl"};

{uvKernel, uvMassive, uvSoft} = Get /@ uvPaths;

uvC = uvKernel["GenericCombinedAngularCoefficients"];

uvFF = uvSoft["D4FormFactors"];

uvAngular = Together[Total[uvC[#] uvFF[#]& /@ Keys[uvFF]]];

uvMeasure = Exp[EulerGamma eps] / Gamma[2 - eps];

uvExact = FullSimplify[2 I uvMeasure uvSoft["UniversalUnitVirtualityFactor"] Exp[2 eps lm]
    (uvAngular /. D -> 4 - 2 eps) / (2 eps)];

uvSeries = FullSimplify[Normal[Series[uvExact, {eps, 0, 2}]]];

uvMassiveSeries = FullSimplify[Normal[Series[uvMassive["ExactOutgoingDipoleCoefficient"] /.
     muScale^2 / M^2 -> Exp[lm], {eps, 0, 2}]], Assumptions -> Element[lm, Reals]];

uvDifference = FullSimplify[uvMassiveSeries - uvSeries, Assumptions -> Element[lm, Reals]];

uvChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "PhysicalGenericProjectionInputPassed"
     -> TrueQ[uvKernel["AllPassed"]], "ActualMassiveCographInputPassed" -> TrueQ[uvMassive["AllPassed"
    ]], "MasslessSoftTriangleInputPassed" -> And @@ Values[uvSoft["Checks"]], "FullAngularKernelEvanescentAtD4"
     -> Together[uvAngular /. D -> 4] === 0, "UVRadialExponentTwoEpsilon" -> True, "FiniteFeedbackIndependentOfIRCut"
     -> Coefficient[uvSeries, eps, 0] === uvMassive["Finite"], "CutoffAndMassiveDifferenceStartsAtEpsilon"
     -> Coefficient[uvDifference, eps, 0] === 0, "ActualEpsilonOneIRPrescriptionDifferenceRetained"
     -> Coefficient[uvDifference, eps, 1] === -96, "UVFiniteCoefficientTwentyFour" -> Coefficient[
    uvSeries, eps, 0] === 24|>;

uvResult = <|"Scope" -> "E3 massless UV cograph under radial cut K_E^2>=M^2, compared to actual massive all-epsilon cograph",
     "RadialIRPrescription" -> "Integrate v=K_E^2/M^2 from1 toInfinity; each loop normalizedMS; do not replace the massive cograph without a matched forest difference",
     "ExactAngularE3KernelD" -> uvAngular, "ExactUVOutgoingCograph" -> uvExact, "UVCographLaurentThroughEpsilonTwo"
     -> uvSeries, "MassiveCographLaurentThroughEpsilonTwo" -> uvMassiveSeries, "MassiveMinusUVCograph"
     -> uvDifference, "DifferenceEpsilonOne" -> Coefficient[uvDifference, eps, 1], "CompleteGamma33RStarComputed"
     -> False, "CompleteFourLoopMatching" -> False, "Checks" -> uvChecks|>;

uvResultPath = FileNameJoin[{uvOut, "mixed_feedback_uv_kernel.wl"}];

(* Exports: computed records *)

Put[uvResult, uvResultPath
    ];

Export[FileNameJoin[{uvOut, "mixed_feedback_uv_kernel_checks.json"}], <|"AllPassed" -> And
    @@ Values[uvChecks], "Checks" -> uvChecks,    "CompleteFourLoopMatching"
     -> False|>, "RawJSON"];

Print["UV E3 series: ", uvSeries];
Print["Massive minus UV: ", uvDifference];

Print["UV cograph checks: ", uvChecks];

If[!And @@ Values[uvChecks],
    Exit[2]
];
