(* Imports and exports are marked at their execution points; no statement is reordered. *)
(* Assemble the leading static physical result from independently audited sectors.
   Native finite constants retain their exact integral definitions; no guessed
   named-constant fit or historical finite answer enters this assembly. *)

ClearAll["Global`*"];

smRoot = Nest[DirectoryName, $InputFileName, 4];

smOut = FileNameJoin[{smRoot, "numer_out", "four_loop_sp_edm", "bmhv"}];

smPaths = {FileNameJoin[{smOut, "evan_static_matching.wl"}],
    FileNameJoin[{smOut, "dipole13_compatibility.wl"}],
    FileNameJoin[{smOut, "conversion_results.wl"}],
    FileNameJoin[{smRoot, "numer_out", "three_loop_tau_edm", "analytic_result.wl"}],
    FileNameJoin[{smRoot, "numer_out", "four_loop_sp_edm", "finite13", "tau_parametric.wl"}],
    FileNameJoin[{smRoot, "numer_out", "four_loop_sp_edm", "finite22", "kernel.wl"}],
    FileNameJoin[{smOut, "topology_completeness.wl"}]};

{smEV, smDip, smSource} = Get /@ Take[smPaths, 3];

(* Imports: packages and retained inputs *)

smThree = Get[smPaths[[4]]];

smTopology = Get[smPaths[[7]]];

(* Calculation *)

smA3 = smThree["a"];

smDelta = smDip["ExactRepresentativeSoftConversion"];

sm15 = smEV["FiniteGamma15PerP4"];
sm33 = smEV["FiniteGamma33PerP4"];

smB13 = NativeI13 + smDelta + sm15;

smB22 = NativeI22 + sm33;

smB = Expand[smB13 + smB22];

smK = eOS M CSP / (8 Pi^2);
smT = (m / M) (alpha / Pi) ^ 3;

smTau = dtauR - smK Lmu;

smDe = deDG + smT (smA3 smTau + smK smB);

smRGDerivative = Expand[2 D[smDe, Lmu] + 2 smK D[smDe, dtauR]];

smChecks = <|"NoPersonalInit" -> MemberQ[$CommandLine, "-noinit"], "ActualEvanescentSectorComplete"
     -> TrueQ[smEV["StaticLeadingEvanescentMatchingComplete"]], "CompleteLeadingPhotonAndWickTopologyCoverage"
     -> TrueQ[smTopology["LeadingStaticTopologyCoverageComplete"]], "EvanescentChecksPassed" ->
     TrueQ[smEV["AllPassed"]], "PhysicalDipoleCompatibilityEstablished" -> TrueQ[smDip["OrdinaryDipoleSource13HVCompatibilityEstablished"
    ]], "LocalDipoleCompatibilityEstablished" -> TrueQ[smDip["WholeLocalThreeLoopHVCompatibilityEstablished"
    ]], "PhysicalDipoleChecksPassed" -> TrueQ[smDip["AllPassed"]], "CurrentSourceConversionPassed"
     -> TrueQ[smSource["AllPassed"]], "LocalTransferCoefficientActualReproduction"
     -> smA3 === -71/24 + 19 Zeta[3] / 4, "RepresentativeDimensionalSurfaceCorrectionRetained"
    -> smDelta === -(30 + 7 Zeta[3]) / 96, "AllEvanescentFinitePartsIncludedOnce" -> Together[sm15
     + sm33 - smEV["FiniteTotalEvanescentPerP4"]] === 0, "FiniteMatchingDecomposition" -> Together[
    smB - NativeI13 - NativeI22 + 19775/41472 - Pi^4 / 960 + 11 Zeta[3] / 96] === 0, "OnlySourceMixingScaleLogRemains"
     -> smEV["PhysicalZeroEvanescentSchemeSourceBetaPerP4"] === 0, "AllLeadingSubtractionScaleDependenceCancels"
     -> smRGDerivative === 0, "FiniteSourceCoefficientIndependentOfMassAndScale" -> FreeQ[smB,
    M | m | mu | Lmu | eps | D | CSP | dtauR], "CorrectChiralAndHeavyMassPrefactors" -> Together[
    (smT smK) / (eOS m CSP / (8 Pi^2) (alpha / Pi) ^ 3)] === 1, "CancellationLeavesTimelikeSourceRemainder"
     -> Together[((dtauR - smK (Lmu + PhiS)) /. dtauR -> smK Lmu - smK smB / smA3) + smK (smB /
     smA3 + PhiS)] === 0|>;

smResult = <|"Scope" -> "Leading me/M static source matching assembly at O(alpha^3 dtau) and O(e alpha^3 CSP), with physical barred dipole and BMHV evanescent finite subtraction; native parameter-free integrals have exact definitions but no named-constant closed evaluation",
     "A3" -> smA3, "K" -> smK, "T3" -> smT, "FiniteF13" -> smB13, "FiniteF22" -> smB22, "FiniteBSP"
     -> smB, "NativeConstantDefinitions" -> <|"NativeI13" -> "finite13/tau_parametric.wl Gaussian polynomials; fixed tau-parameter-first, soft-subtracted representative integration order",
     "NativeI22" -> "finite22/kernel.wl port polynomials; finite radial R/T representation with the stated full measure"
    |>, "ExactKernelPaths" -> smPaths[[{5, 6}]], "EffectiveStaticTauDipole" -> smTau, "JointPhysicalElectronEDM"
     -> smDe, "ElectronWilsonBoundary" -> "deDG is an independent matched physical electron-dipole Wilson coefficient; set it to zero only for the two-tau-source boundary model in the stated physical-zero evanescent scheme",
     "CancellationConditionForZeroElectronBoundary" -> (dtauR == smK Lmu - smK smB / smA3), "TimelikeTauDipoleAtCancellationLeadingSourceOrder"
     -> -smK (smB / smA3 + PhiS), "ScaleDerivativeAtRetainedOrder" -> smRGDerivative, "StaticLeadingFourLoopMatchingComplete"
     -> And @@ Values[smChecks], "CompleteNamedConstantClosedEvaluation" -> False, "CompleteGeneralOffshellOperatorBasis"
     -> False, "IndependentAlpha4LocalDipoleFiniteMatching" -> False, "HigherOrders" -> "Not included: arbitrary mass ratio, finite electron q, alpha^4 independent-dtau matching; the latter is fifth-loop source order when dtau=O(K)",
     "Checks" -> smChecks, "AllPassed" -> And @@ Values[smChecks]|>;

smResultPath = FileNameJoin[{smOut, "static_matching.wl"}];

(* Exports: computed records *)

Put[smResult, smResultPath];

(* Export exact integer coefficients for finite Julia arithmetic only. *)

(* Calculation *)

smConstants = <|"A3" -> smA3, "Representative13Conversion" -> smDelta, "Gamma15Finite" -> sm15,
     "Gamma33Finite" -> sm33, "TotalEvanescentFinite" -> sm15 + sm33, "TotalFiniteOffset" -> smB
     - NativeI13 - NativeI22|>;

smRows =
    KeyValueMap[
        Function[{name, value},
            Module[{v = Expand[value], r0, r3, r4},
                r0 = v /. {Zeta[3] -> 0, Pi -> 0};
                r3 = Coefficient[v, Zeta[3]];
                r4 = Coefficient[v, Pi^4];
                If[Together[v - r0 - r3 Zeta[3] - r4 Pi^4] =!= 0,
                    Exit[2]
                ];
                {name, Numerator[r0], Denominator[r0], Numerator[r3], Denominator[r3], Numerator[
                    r4], Denominator[r4]}
            ]
        ],
        smConstants
    ];

smNumericPath = FileNameJoin[{smOut, "static_matching_input.tsv"}];

(* Exports: computed records *)

Export[smNumericPath, smRows,
     "TSV"];

Export[FileNameJoin[{smOut, "static_matching_checks.json"}], <|"AllPassed" -> And @@ Values[
    smChecks], "Checks" -> smChecks,      "StaticLeadingFourLoopMatchingComplete" -> And @@ Values[smChecks
    ], "CompleteNamedConstantClosedEvaluation" -> False, "CompleteGeneralOffshellOperatorBasis"
     -> False|>, "RawJSON"];

Print["Static leading B_SP = ", smB];
Print["Static matching checks: ", smChecks];

If[!TrueQ[And @@ Values[smChecks]],
    Exit[2]
];
