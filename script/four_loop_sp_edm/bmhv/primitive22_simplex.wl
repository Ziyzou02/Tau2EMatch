(* Imports and exports are marked at their execution points; no statement is reordered. *)

(* Imports: packages and retained inputs *)

(* Perform one triangle parameter integral analytically in the actual
   rank3 primitive. The remaining angular integral is not a final matching
   coefficient: overlapping endpoints and all-epsilon forests remain. *)

ClearAll["Global`*"];

(* Calculation *)

psRoot = Nest[DirectoryName, $InputFileName, 4];

psOut = FileNameJoin[{psRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

psInput = FileNameJoin[{psOut, "primitive22_endpoint.wl"}];

(* Imports: packages and retained inputs *)

psData = Get[psInput];

(* Calculation *)

psKernel = psData["AdaptedEuclideanParameterKernel"];

psD0 = tt + (1 - vv) - 2 Sqrt[tt] cc (1 - vv);

psDQ = tt + (1 - vv) ^ 2 - 2 Sqrt[tt] cc (1 - vv);

psNumerator = Factor[psKernel (psD0 - ss psDQ)];

psA = Factor[psNumerator /. ss -> 0];
psB = Factor[Coefficient[psNumerator, ss]];

psJ1 = (-Log[1 - zz] - zz) / zz^2;

psJ2 = (-Log[1 - zz] - zz - zz^2 / 2) / zz^3;

psPrimitive1 = (-Log[1 - zz ss] - zz ss) / zz^2;

psPrimitive2 = (-Log[1 - zz ss] - zz ss - zz^2 ss^2 / 2) / zz^3;

psIntegrated = psA / psD0 jj1[psDQ / psD0] + psB / psD0 jj2[psDQ / psD0];

psChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"],  "EuclideanDeltaLinearInSimplexRadius" -> Together[psData["EuclideanTriangleDelta"
    ] - ss (psD0 - ss psDQ)] === 0, "RemainingNumeratorLinearInSimplexRadius" -> Together[psNumerator
     - psA - ss psB] === 0, "FirstPrimitiveDerivativeExact" -> Together[D[psPrimitive1, ss] - ss
     / (1 - zz ss)] === 0, "SecondPrimitiveDerivativeExact" -> Together[D[psPrimitive2, ss] - ss
    ^2 / (1 - zz ss)] === 0, "UpperEndpointHasPhysicalSimplexLogArgument" -> Together[psD0 - psDQ
     - vv (1 - vv)] === 0, "NoUnsubtractedQuadraturePerformed" -> True|>;

psResult = <|
     "IntegratedSimplexRadiusKernel" -> psIntegrated, "CoefficientA" -> psA, "CoefficientB" ->
    psB, "D0" -> psD0, "DQ" -> psDQ, "J1Exact" -> psJ1, "J2Exact" -> psJ2, "J1SmallArgumentSeries"
     -> Normal[Series[psJ1, {zz, 0, 6}]], "J2SmallArgumentSeries" -> Normal[Series[psJ2, {zz, 0,
     6}]], "PositiveDenominatorIdentity" -> HoldForm[D0 - DQ == vv (1 - vv)], "RemainingDomain"
     -> HoldForm[tt > 0 && -1 < cc < 1 && 0 < vv < 1], "HardSubtractionAfterSimplexRadiusIntegral"
     -> psData["MixedHardSubtractionProfile"] / (2 tt^2), "AllOverlappingEndpointBoundsProved"
    -> False, "NumericalQuadraturePerformed" -> False, "CompleteFourLoopMatching" -> False, "Checks"
     -> psChecks|>;

psResultPath = FileNameJoin[{psOut, "primitive22_simplex.wl"}];

(* Exports: computed records *)

Put[psResult, psResultPath];

Export[FileNameJoin[{psOut, "primitive22_simplex_checks.json"}], <|"AllPassed" -> And @@ Values[
    psChecks], "Checks" -> psChecks,    "CompleteFourLoopMatching" -> False|>, "RawJSON"];

Print["Rank3 simplex integral checks: ", psChecks];

If[!And @@ Values[psChecks],
    Exit[2]
];
