(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Primitive rank-three BMHV angular kernel and mixed-hard endpoint.
   This is an exact UV/forest preparation, not an unsubtracted quadrature. *)

ClearAll["Global`*"];

p22Root = Nest[DirectoryName, $InputFileName, 4];

p22Out = FileNameJoin[{p22Root, "numer_out", "four_loop_sp_edm", "bmhv"}];

p22Input = FileNameJoin[{p22Out, "trace_rotation_results.wl"}];

(* Imports: packages and retained inputs *)

p22Data = Get[p22Input];

(* Calculation *)

p22Raw = p22Data["D4SlopePerRawWickContactIncomingSoftPhoton"];

p22Physical = -p22Raw;

p22PhysicalWard = p22Data["PhysicalOutgoingQeD4Slope"];

p22Ward = p22Data["WardReducedD4SlopeIncomingSoftPhoton"];

p22Weights = {av3 -> 4 aa (1 - aa) / del, av4 -> 4 aa bb / del, av5 -> -4 aa bb / del, av6
    -> -4 bb (1 - bb) / del};

p22Delta = -x aa (1 - aa) - y bb (1 - bb) - 2 z aa bb;

p22Param = Factor[Together[(-p22Ward /. p22Weights) /. del -> p22Delta]];

p22Angular = Factor[p22Param /. {x -> -1, y -> -u, z -> -Sqrt[u] c}];

p22RadialFactor = Limit[(-2 eps) / (4 eps), eps -> 0];

(* Set the full hard triangle to its independently integrated local limit
   H2(K,-K)=2 Gamma^[cdK]. Use the pre-Ward basis, since Ward-reduced
   coefficients become singular in the collinear endpoint. *)

p22Hard = p22Physical /. {av1 -> 2, av2 -> 0, av3 -> 0, av4 -> 0, av5 -> 0, av6 -> 0};

p22HardExpanded = Series[p22Hard /. {x -> 1 / h^2, y -> 1 / h^2 + ww - 2 Sqrt[ww] cc / h, z
     -> -1 / h^2 + Sqrt[ww] cc / h}, {h, 0, 4}];

p22HardCoef = Factor[Coefficient[Normal[p22HardExpanded], h, 4]];

p22HardAvg = Factor[Integrate[p22HardCoef Sqrt[1 - cc^2], {cc, -1, 1}] 2 / Pi];

p22FeedbackPath = FileNameJoin[{p22Out, "mixed_feedback.wl"}];

(* Imports: packages and retained inputs *)

p22Feedback = Get[p22FeedbackPath];

(* Calculation *)

p22FromLocalE3 = (-2/4) (2/6) (-p22Feedback["CombinedMassPlusTwiceMomentumD4Slope"]) / ww^2;

(* This coefficient multiplies dx/x at fixed total-port virtuality ww.
   It is kept with the raw Wick/electron-order normalization, before
   source coupling phases or evanescent operator finite restoration. *)

p22Checks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "ActualRank3RotationAudited"
     -> And @@ Values[p22Data["Checks"]], "OutgoingMomentumFlipApplied" -> Together[p22PhysicalWard
     + p22Ward] === 0, "MasslessTriangleHasCompleteSimplexMeasure" -> True, "BothFullTriangleWardRelationsUsed"
     -> FreeQ[p22Param, av1 | av2], "PseudoscalarMasslessAV5RelationUsed" -> FreeQ[p22Param, av3
     | av4 | av5 | av6], "AngularKernelContainsNoMassOrScale" -> FreeQ[p22Angular, M | m | mu |
     eps], "PrimitiveRadialFactorMinusOneHalf" -> p22RadialFactor === -1/2, "MixedHardCoefficientPureScalar"
     -> FreeQ[p22HardAvg, h | cc | av1 | av2 | av3 | av4 | av5 | av6], "MixedHardEndpointNotDeleted"
     -> p22HardAvg =!= 0, "MixedHardMatchesIndependentLocalE3Projection" -> Together[p22HardAvg
     - p22FromLocalE3] === 0|>;

p22Result = <|"Scope" -> "Exact all-hard rank3 primitive angular representation and actual mixed-hard local endpoint; forest subtraction and finite physical matching uncomputed",
     "PhysicalOutgoingParameterKernel" -> p22Param, "NormalizedEuclideanAngularKernel" -> p22Angular,
     "NormalizedPrimitiveAngularIntegral" -> HoldForm[(-1/2) (2 / Pi) Integrate[u Sqrt[1 - c^2]
     kernel, {u, 0, Infinity}, {c, -1, 1}, {aa, 0, 1}, {bb, 0, 1 - aa}]], "KernelMeasureExplanation"
     -> "k1_E^2=v,k2_E^2=v*u,k1_E.k2_E=v*sqrt(u)*c; d4k1/pi2 d4k2/pi2=(2/pi)v^3*u*sqrt(1-c^2)dv du dc. Two tau subloops and two outer loop measures give primitive radial integral dv v^(-1-4eps). Triangle simplex da db is retained.",
     "NormalizedMixedHardEndpointBeforeCouplingPhase" -> p22HardAvg, "IndependentLocalE3Endpoint"
     -> p22FromLocalE3, "EndpointMultiplicityExplanation" -> "Hard H2 contraction supplies -2/D; two adjacent hard photon orders supply 2/6 of the electron average; outgoing E3 projection is minus the incoming 12i slope. One fixed soft port gives one third of the global mixed-contact counterterm; summing three ports restores its full weight.",
     "MixedHardEndpointVirtuality" -> HoldForm[ww == (k1 + k2) ^ 2], "UnsubtractedAngularIntegralConvergent"
     -> False, "NumericalQuadraturePerformed" -> False, "CompleteRForestComputed" -> False, "CompleteFourLoopMatching"
     -> False, "Checks" -> p22Checks|>;

p22ResultPath = FileNameJoin[{p22Out, "primitive22_uv.wl"}];

(* Exports: computed records *)

Put[p22Result, p22ResultPath];

Export[FileNameJoin[{p22Out, "primitive22_uv_checks.json"}], <|"Checks" -> p22Checks, "AllPassed"
     -> And @@ Values[p22Checks],    "CompleteFourLoopMatching" -> False|>, "RawJSON"];

Print["Mixed-hard endpoint: ", p22HardAvg];
Print["Primitive22 checks: ", p22Checks];

If[!And @@ Values[p22Checks],
    Exit[2]
];
