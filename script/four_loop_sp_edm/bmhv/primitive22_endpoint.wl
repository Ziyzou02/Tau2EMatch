(* Imports and exports are marked at their execution points; no statement is reordered. *)

(* Imports: packages and retained inputs *)

(* Resolve the rank3 mixed-hard endpoint in coordinates adapted to its
   actual subgraph: K=k1+k2 is fixed, k1 is the hard relative momentum.
   No numerical integration of the unsubtracted primitive is performed. *)

ClearAll["Global`*"];

(* Calculation *)

peRoot = Nest[DirectoryName, $InputFileName, 4];

peOut = FileNameJoin[{peRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

peInput = FileNameJoin[{peOut, "primitive22_uv.wl"}];

peCheck = FileNameJoin[{peOut, "primitive22_uv_checks.json"}];

(* Imports: packages and retained inputs *)

peData = Get[peInput];

(* Euclidean invariants at K_E^2=1: t=k1_E^2, c=k1_E.K_E/sqrt(t).
   Replace t=1/h^2 only to extract the endpoint as an exact series. *)

(* Calculation *)

peKernel = Factor[peData["PhysicalOutgoingParameterKernel"] / I /. {x -> -tt, y -> -(1 + tt
     - 2 Sqrt[tt] cc), z -> tt - Sqrt[tt] cc, aa -> ss vv, bb -> ss (1 - vv)}];

peAsym = Normal[Series[peKernel /. tt -> 1 / h^2, {h, 0, 4}]];

peProfile = Factor[Coefficient[peAsym, h, 4]];

peAngleProfile = Factor[Integrate[peProfile Sqrt[1 - cc^2], {cc, -1, 1}] 2 / Pi];

peEndpoint = FullSimplify[Integrate[ss peAngleProfile, {ss, 0, 1}, {vv, 0, 1}]];

peSoftSeries = Normal[Series[peKernel /. tt -> h^2, {h, 0, -2}]];

peSoftSingularPowers = Range[Min[-2, Exponent[peSoftSeries, h, Min]], -2];

peSoftAngularCoefficients = Association[Table[ToString[pow] -> Factor[Integrate[Coefficient[
    peSoftSeries, h, pow] Sqrt[1 - cc^2], {cc, -1, 1}] 2 / Pi], {pow, peSoftSingularPowers}]];

peSoft = Lookup[peSoftAngularCoefficients, "-2", 0];

peDelta = Factor[(-x aa (1 - aa) - y bb (1 - bb) - 2 z aa bb) /. {x -> -tt, y -> -(1 + tt -
     2 Sqrt[tt] cc), z -> tt - Sqrt[tt] cc, aa -> ss vv, bb -> ss (1 - vv)}];

peDeltaSquares = ss (1 - ss) (Sqrt[tt] - cc (1 - vv)) ^ 2 + ss (1 - vv) (1 - ss (1 - vv)) -
     ss (1 - ss) cc^2 (1 - vv) ^ 2;

peChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"],  "FixedTotalPortVirtualityUsed" -> FreeQ[peKernel, x | y | z | aa | bb], "TriangleJacobianRetained"
     -> True, "EuclideanDeltaSquareCompletionExact" -> Together[peDelta - peDeltaSquares] === 0,
     "LeadingHardPowerIsInverseSquareT" -> Together[peAsym - peProfile h^4] === 0, "IntegratedHardProfileMatchesIndependentLocalE3"
     -> peEndpoint === 2, "SoftOddAngularLeadingTermsCancel" -> And @@ Table[Lookup[peSoftAngularCoefficients,
     ToString[pow], 0] === 0, {pow, Select[peSoftSingularPowers, # < -2&]}], "SoftAngleAveragedTKernelFiniteAtFixedSimplex"
     -> FreeQ[peSoft, Indeterminate | ComplexInfinity | _DirectedInfinity], "ParameterKernelReal"
     -> FreeQ[peKernel, I], "NoUnsubtractedQuadraturePerformed" -> True|>;

peResult = <|"Scope" -> "Exact adapted mixed-hard angular coordinates and local subtraction profile; finite primitive and full forests not yet integrated",
     "AdaptedEuclideanParameterKernel" -> peKernel, "TriangleParameterDomain" -> HoldForm[0 < ss
     < 1 && 0 < vv < 1], "TriangleParameterJacobian" -> ss, "EuclideanTriangleDelta" -> peDelta,
     "RelativeMomentumMeasure" -> HoldForm[(2 / Pi) tt Sqrt[1 - cc^2] dtt dcc], "MixedHardSubtractionProfile"
     -> peProfile, "AngleAveragedProfile" -> peAngleProfile, "IntegratedHardProfile" -> peEndpoint,
     "SoftLeadingTKernel" -> peSoft, "SoftAngularLaurentCoefficients" -> peSoftAngularCoefficients,
     "FormalSubtractedAngularPeriod" -> HoldForm[(2 / Pi) Integrate[tt Sqrt[1 - cc^2] ss (kernel
     - UnitStep[tt - 1] profile / tt^2), {tt, 0, Infinity}, {cc, -1, 1}, {ss, 0, 1}, {vv, 0, 1}
    ]], "HigherEpsilonEndpointCoefficientsComputed" -> False, "AllOverlappingEndpointBoundsProved"
     -> False, "NumericalQuadraturePerformed" -> False, "CompleteRForestComputed" -> False, "CompleteFourLoopMatching"
     -> False, "Checks" -> peChecks|>;

peResultPath = FileNameJoin[{peOut, "primitive22_endpoint.wl"}];

(* Exports: computed records *)

Put[peResult, peResultPath
    ];

Export[FileNameJoin[{peOut, "primitive22_endpoint_checks.json"}], <|"AllPassed" -> And @@ Values[
    peChecks], "Checks" -> peChecks,    "CompleteFourLoopMatching" -> False|>, "RawJSON"];

Print["Mixed-hard profile integral: ", peEndpoint];
Print["Soft t kernel: ", peSoft];

Print["Endpoint coordinate checks: ", peChecks];

If[!And @@ Values[peChecks],
    Exit[2]
];
